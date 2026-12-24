"""File input/output for AutoSongSegmentLabel.

Python port of GetData.m and the readers it calls (ReadOKrankData.m,
soundin_copy.m/read_labv_file_copy.m for Observer files, audioread for wav and
read_Intan_RHD2000_file_rrForGetData.m), plus helpers to read and write the
``.not.mat`` note files used throughout ASSL.
"""

import functools
import os
import struct

import numpy as np
import scipy.io as sio


# --------------------------------------------------------------------------
# Raw data readers
# --------------------------------------------------------------------------

def read_okrank(directory, filename, chan_no):
    """Port of ReadOKrankData.m. Returns (data, fs)."""
    chan_no = int(chan_no)
    datafile = os.path.join(directory, filename)
    recfile = datafile + '.rec'
    fs = None
    nchan = None
    nsamples = None
    if not os.path.exists(recfile):
        return np.array([]), None
    with open(recfile, 'r', errors='replace') as f:
        for line in f:
            if 'ai_freq' in line:
                fs = float(line[line.index(':') + 1:])
            if 'n_ai_chan' in line:
                nchan = int(float(line[line.index(':') + 1:]))
            if 'n_samples' in line:
                nsamples = int(float(line[line.index(':') + 1:]))
                break
    raw = np.fromfile(datafile, dtype='<u2')
    data = raw[(chan_no - 1)::nchan].astype(float)
    data = (data - 32768) * 10 / 32768
    if nsamples is not None and len(data) != nsamples:
        print('No of samples does not match that of recfile: ' + filename)
    return data, fs


def read_observer(directory, filename, chan_no):
    """Port of soundin_copy(..., 'obs<chan>r') -> read_labv_file_copy.m.

    Observer (LabView) files: big-endian int16 interleaved channels with a
    text ``.rec`` header. Channel spec uses the 'reverse' orientation as in
    the MATLAB code, i.e. 'obs0r' is the last channel.
    """
    path = os.path.join(directory, filename)
    base = path[:path.rfind('.') + 1]
    recfile = base + 'rec'
    adfreq = 32000
    nscans = 0
    nchans = 0
    with open(recfile, 'r', errors='replace') as f:
        first = f.readline()
        if not first.startswith('File create'):
            raise IOError(path + ' is not a Labview datafile.')
        for line in f:
            if line.startswith('ADFREQ ='):
                adfreq = int(line.split('=')[1])
            elif line.startswith('Samples ='):
                nscans = int(line.split('=')[1])
            elif line.startswith('Chans ='):
                nchans = int(line.split('=')[1])
    channel = nchans - int(chan_no) - 1       # 'reverse' orientation
    if channel > nchans - 1 or channel < 0:
        raise ValueError('Selected channel is out of range.')
    raw = np.fromfile(path, dtype='>i2')
    data = raw[channel::nchans].astype(float)
    if len(data) != nscans:
        print('Number of data points read does not match the # of samples in recfile.')
    # GetData scales observer data by 5/32768
    return data * 5 / 32768, float(adfreq)


def read_wav(directory, filename, chan_no=1):
    """Equivalent to MATLAB audioread (returns floats in [-1, 1])."""
    path = os.path.join(directory, filename)
    try:
        import soundfile as sf
        data, fs = sf.read(path, dtype='float64', always_2d=True)
    except Exception:
        from scipy.io import wavfile
        fs, data = wavfile.read(path)
        if data.dtype.kind == 'i':
            data = data / float(np.iinfo(data.dtype).max + 1)
        elif data.dtype.kind == 'u':
            data = (data.astype(float) - 128) / 128.0
        data = np.atleast_2d(np.asarray(data, dtype=float))
        if data.shape[0] == 1 and data.shape[1] > 1 and data.ndim == 2:
            data = data.T
    # MATLAB's GetData returns all channels for wav; ASSL always uses the
    # first column via vector operations, so return the first channel.
    return np.asarray(data[:, 0], dtype=float), float(fs)


def _read_qstring(f):
    (length,) = struct.unpack('<I', f.read(4))
    if length == 0xFFFFFFFF:
        return ''
    raw = f.read(length)
    return raw.decode('utf-16-le', errors='replace')


def read_intan_rhd(directory, filename, channel):
    """Port of read_Intan_RHD2000_file_rrForGetData.m.

    ``channel`` is either an amplifier chip channel number, or a string such
    as 'ANALOG-IN-1' selecting a board ADC channel.
    """
    path = os.path.join(directory, filename)
    filesize = os.path.getsize(path)
    with open(path, 'rb') as f:
        rd = lambda fmt: struct.unpack('<' + fmt, f.read(struct.calcsize('<' + fmt)))
        (magic,) = rd('I')
        if magic != 0xC6912702:
            raise IOError('Unrecognized file type.')
        main_ver, sec_ver = rd('hh')
        nblock = 60 if main_ver == 1 else 128
        (sample_rate,) = rd('f')
        rd('h')            # dsp_enabled
        rd('fff')          # actual dsp cutoff, lower, upper bw
        rd('fff')          # desired dsp cutoff, lower, upper bw
        (notch_mode,) = rd('h')
        notch_freq = {1: 50, 2: 60}.get(notch_mode, 0)
        rd('ff')           # impedance test freqs
        for _ in range(3):
            _read_qstring(f)
        num_temp = 0
        if (main_ver == 1 and sec_ver >= 1) or main_ver > 1:
            (num_temp,) = rd('h')
        board_mode = 0
        if (main_ver == 1 and sec_ver >= 3) or main_ver > 1:
            (board_mode,) = rd('h')
        if main_ver > 1:
            _read_qstring(f)
        amp, aux, sup, adc, din, dout = [], [], [], [], [], []
        (ngroups,) = rd('h')
        for g in range(ngroups):
            _read_qstring(f)
            _read_qstring(f)
            enabled, nch, _namp = rd('hhh')
            if nch > 0 and enabled > 0:
                for _ in range(nch):
                    native = _read_qstring(f)
                    _read_qstring(f)
                    native_order, _custom_order, sig_type, ch_enabled, chip_ch, stream = rd('hhhhhh')
                    rd('hhhh')
                    rd('ff')
                    ch = {'native_channel_name': native, 'native_order': native_order,
                          'chip_channel': chip_ch, 'board_stream': stream}
                    if ch_enabled:
                        [amp, aux, sup, adc, din, dout][sig_type].append(ch)
        bpb = nblock * 4 + nblock * 2 * len(amp) + (nblock // 4) * 2 * len(aux)
        bpb += 2 * len(sup) + nblock * 2 * len(adc)
        if din:
            bpb += nblock * 2
        if dout:
            bpb += nblock * 2
        if num_temp > 0:
            bpb += 2 * num_temp
        header_end = f.tell()
        nblocks = (filesize - header_end) // bpb
        dt = [('t', '<i4' if ((main_ver == 1 and sec_ver >= 2) or main_ver > 1) else '<u4', (nblock,))]
        if amp:
            dt.append(('amp', '<u2', (len(amp), nblock)))
        if aux:
            dt.append(('aux', '<u2', (len(aux), nblock // 4)))
        if sup:
            dt.append(('sup', '<u2', (len(sup),)))
        if num_temp > 0:
            dt.append(('temp', '<i2', (num_temp,)))
        if adc:
            dt.append(('adc', '<u2', (len(adc), nblock)))
        if din:
            dt.append(('din', '<u2', (nblock,)))
        if dout:
            dt.append(('dout', '<u2', (nblock,)))
        blocks = np.fromfile(f, dtype=np.dtype(dt), count=nblocks)

    if isinstance(channel, str) and 'ANALOG-IN' in channel.upper():
        idx = [i for i, c in enumerate(adc) if c['native_channel_name'].upper() == channel.upper()]
        raw = blocks['adc'][:, idx[0], :].reshape(-1).astype(float)
        if board_mode == 1:
            data = 152.59e-6 * (raw - 32768)
        elif board_mode == 13:
            data = 312.5e-6 * (raw - 32768)
        else:
            data = 50.354e-6 * raw
        return data, float(sample_rate)
    idx = [i for i, c in enumerate(amp) if c['chip_channel'] == int(channel)]
    raw = blocks['amp'][:, idx[0], :].reshape(-1).astype(float)
    data = 0.195 * (raw - 32768)
    if notch_freq > 0 and main_ver < 3:
        data = _intan_notch(data, sample_rate, notch_freq, 10)
    return data, float(sample_rate)


def _intan_notch(x, fs, fnotch, bw):
    from scipy.signal import lfilter
    tstep = 1.0 / fs
    fc = fnotch * tstep
    d = np.exp(-2 * np.pi * (bw / 2) * tstep)
    b = (1 + d * d) * np.cos(2 * np.pi * fc)
    a1, a2 = -b, d * d
    a = (1 + d * d) / 2
    bb = np.array([a, -2 * a * np.cos(2 * np.pi * fc), a])
    out = np.empty_like(x)
    out[:2] = x[:2]
    # Same recursion as the MATLAB loop, starting from sample 3
    y = lfilter(bb, [1, a1, a2], x[2:], zi=_notch_zi(x, out, bb, a1, a2))[0]
    out[2:] = y
    return out


def _notch_zi(x, out, bb, a1, a2):
    # Initial conditions so the lfilter output equals the MATLAB recursion
    # that starts at i = 3 using x(1..2) and out(1..2) = x(1..2).
    from scipy.signal import lfiltic
    return lfiltic(bb, [1, a1, a2], y=[out[1], out[0]], x=[x[1], x[0]])


@functools.lru_cache(maxsize=4)
def _get_data_cached(directory, filename, file_type, chan_no, mtime):
    return _get_data(directory, filename, file_type, chan_no)


def _get_data(directory, filename, file_type, chan_no):
    file_type = file_type.lower()
    if file_type == 'okrank':
        return read_okrank(directory, filename, chan_no)
    if file_type == 'obs':
        return read_observer(directory, filename, chan_no)
    if file_type == 'wav':
        return read_wav(directory, filename, chan_no)
    if file_type in ('intan', 'rhd'):
        return read_intan_rhd(directory, filename, chan_no)
    raise ValueError('Unknown file type ' + file_type)


def get_data(directory, filename, file_type, chan_no):
    """Port of GetData.m. Returns (RawData as 1-D float array, Fs).

    Results are cached (keyed on the file's modification time) because the
    MATLAB GUI re-reads the same file after every edit.
    """
    filename = os.path.basename(filename.replace('\\', '/'))
    path = os.path.join(directory, filename)
    try:
        mtime = os.path.getmtime(path)
    except OSError:
        mtime = 0
    key_chan = chan_no if isinstance(chan_no, str) else float(chan_no)
    data, fs = _get_data_cached(directory, filename, file_type, key_chan, mtime)
    return data.copy(), fs


# --------------------------------------------------------------------------
# Note files (.not.mat)
# --------------------------------------------------------------------------

def labels_to_str(labels):
    """Convert MATLAB labels (char array, empty double, cell...) to str."""
    if labels is None:
        return ''
    if isinstance(labels, str):
        return labels
    arr = np.asarray(labels)
    if arr.size == 0:
        return ''
    if arr.dtype.kind in 'US':
        return ''.join(arr.ravel().tolist())
    if arr.dtype.kind in 'iuf':
        return ''.join(chr(int(v)) for v in arr.ravel())
    return ''.join(str(v) for v in arr.ravel())


def to_vec(x):
    """Convert loaded MATLAB numeric to a 1-D float numpy array."""
    if x is None:
        return np.zeros(0)
    arr = np.asarray(x, dtype=float).ravel()
    return arr


def load_note_file(path):
    """Load a .not.mat note file. Returns a dict with python types."""
    m = sio.loadmat(path, squeeze_me=True, chars_as_strings=True)
    out = {
        'onsets': to_vec(m.get('onsets')),
        'offsets': to_vec(m.get('offsets')),
        'labels': labels_to_str(m.get('labels')),
    }
    for k in ('threshold', 'sm_win', 'min_int', 'min_dur', 'template_match', 'FileLength'):
        if k in m:
            out[k] = m[k]
    if 'threshold' in out:
        out['threshold'] = to_vec(out['threshold'])
    return out


def save_note_file(path, onsets, offsets, labels, threshold=None, sm_win=None,
                   min_int=None, min_dur=None, **extra):
    """Save a note file in the same layout as the MATLAB GUI."""
    d = {
        'onsets': np.asarray(onsets, dtype=float).reshape(-1, 1),
        'offsets': np.asarray(offsets, dtype=float).reshape(-1, 1),
        'labels': labels if labels else np.zeros((0, 0)),
    }
    if threshold is not None:
        d['threshold'] = np.atleast_1d(np.asarray(threshold, dtype=float)).reshape(1, -1)
    if sm_win is not None:
        d['sm_win'] = float(sm_win)
    if min_int is not None:
        d['min_int'] = float(min_int)
    if min_dur is not None:
        d['min_dur'] = float(min_dur)
    for k, v in extra.items():
        d[k] = v
    sio.savemat(path, d, do_compression=False)


def read_file_list(path):
    """Read a text file list, one file per line (like textscan %s)."""
    with open(path, 'r', errors='replace') as f:
        return [ln.strip() for ln in f if ln.strip()]


# --------------------------------------------------------------------------
# Template files (.template.mat)
# --------------------------------------------------------------------------

def _struct_list(x):
    """Turn a loaded MATLAB struct / struct array into a list of dicts."""
    if x is None:
        return []
    if isinstance(x, np.ndarray):
        return [_struct_to_dict(e) for e in x.ravel()]
    return [_struct_to_dict(x)]


def _struct_to_dict(s):
    if isinstance(s, dict):
        return s
    if hasattr(s, '_fieldnames'):
        return {k: getattr(s, k) for k in s._fieldnames}
    if isinstance(s, np.void) and s.dtype.names:
        return {k: s[k] for k in s.dtype.names}
    return {'value': s}


def _cell_list(x):
    if isinstance(x, np.ndarray) and x.dtype == object:
        return list(x.ravel())
    return [x]


def load_syllable_templates(path):
    """Load a MATLAB SyllableTemplates file.

    Returns a list (one per syllable label) of lists (one per example) of
    lists of warp dicts, each with keys 'Label' (str) and 'MotifTemplate'
    (2-D array), plus any other fields present.
    """
    m = sio.loadmat(path, squeeze_me=True, struct_as_record=False)
    st = m['SyllableTemplates']
    out = []
    for syl in _cell_list(st):
        examples = []
        for ex in _cell_list(syl):
            exd = _struct_to_dict(ex)
            warps = []
            for w in _struct_list(exd.get('MotifTemplate')):
                w = dict(w)
                w['Label'] = labels_to_str(w.get('Label'))
                w['MotifTemplate'] = np.atleast_2d(np.asarray(w['MotifTemplate'], dtype=float))
                warps.append(w)
            examples.append(warps)
        out.append(examples)
    return out


def save_syllable_templates(path, templates):
    """Save templates (format of load_syllable_templates) as a MATLAB file."""
    top = np.empty((1, len(templates)), dtype=object)
    for k, examples in enumerate(templates):
        ex_cell = np.empty((1, len(examples)), dtype=object)
        for e, warps in enumerate(examples):
            fields = list(warps[0].keys())
            sarr = np.zeros((1, len(warps)), dtype=[(f, object) for f in fields])
            for i, w in enumerate(warps):
                for f in fields:
                    v = w.get(f)
                    if isinstance(v, np.ndarray) and v.ndim == 1:
                        v = v.reshape(-1, 1)
                    sarr[0, i][f] = v if v is not None else np.zeros((0, 0))
            ex_cell[0, e] = {'MotifTemplate': sarr}
        top[0, k] = ex_cell
    sio.savemat(path, {'SyllableTemplates': top}, do_compression=True)

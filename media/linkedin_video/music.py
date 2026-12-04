"""Original soundtrack for the project video, synthesised from scratch (no samples, no third-party music).
100 BPM, one bar = 2.4 s, chords Am F C G. One steady groove throughout (no risers or drops). Writes music.wav (44.1 kHz stereo), 81.6 s.
"""
import numpy as np
from scipy.signal import butter, sosfilt, fftconvolve

SR = 44100
DUR = 81.6
BEAT = 0.6
BAR = 2.4
N = int(DUR * SR) + SR * 2
rng = np.random.default_rng(7)


def buf():
    return np.zeros((N, 2))


def lp(x, f, order=2):
    return sosfilt(butter(order, f, 'low', fs=SR, output='sos'), x, axis=0)


def hp(x, f, order=2):
    return sosfilt(butter(order, f, 'high', fs=SR, output='sos'), x, axis=0)


def bp(x, lo, hi, order=2):
    return sosfilt(butter(order, [lo, hi], 'band', fs=SR, output='sos'), x, axis=0)


def place(dst, sig, t, gain=1.0, pan=0.0):
    i = int(t * SR)
    if i >= len(dst):
        return
    sig = sig[: len(dst) - i]
    l, r = np.cos((pan + 1) * np.pi / 4), np.sin((pan + 1) * np.pi / 4)
    if sig.ndim == 1:
        dst[i:i + len(sig), 0] += sig * gain * l * 1.414
        dst[i:i + len(sig), 1] += sig * gain * r * 1.414
    else:
        dst[i:i + len(sig)] += sig * gain


def tt(d):
    return np.arange(int(d * SR)) / SR


def saw(f, d, phase=0.0):
    x = tt(d) * f + phase
    return 2 * (x - np.floor(x + 0.5))


def midi(m):
    return 440 * 2 ** ((m - 69) / 12)


# chords (MIDI): Am, F, C, G
CHORDS = [[57, 60, 64], [53, 57, 60], [60, 64, 67], [55, 59, 62]]
ROOTS = [33, 29, 36, 31]  # A1 F1 C2 G1
NBARS = int(round(DUR / BAR))

pad, arp, bass, drums, fx, send = buf(), buf(), buf(), buf(), buf(), buf()
kick_times = []

# section helpers (bar index ranges)
# One steady arrangement for the whole track: no build-ups, drops, risers or impacts.

# ---------- pad ----------
for b in range(NBARS):
    ch = CHORDS[b % 4]
    d = BAR + 0.8
    x = np.zeros(int(d * SR))
    for m in ch + [ch[0] + 12]:
        for det in (-0.08, 0.0, 0.08):
            x += saw(midi(m + det), d, rng.random())
    env = np.minimum(1, tt(d) / 0.6) * np.minimum(1, (d - tt(d)) / 0.8)
    x = lp(x * env, 1300, 2) * 0.05
    place(pad, x, b * BAR, 1.0, -0.25)
    place(pad, np.roll(x, 300), b * BAR, 1.0, 0.25)

# ---------- soft arpeggio (eighth notes) ----------
PATTERN = [0, 1, 2, 3, 2, 1, 2, 3]
for b in range(NBARS):
    ch = CHORDS[b % 4]
    tones = [ch[0] + 12, ch[1] + 12, ch[2] + 12, ch[0] + 24]
    for s in range(8):
        f = midi(tones[PATTERN[s]])
        d = 0.5
        x = np.sin(2 * np.pi * f * tt(d)) + 0.15 * np.sin(2 * np.pi * 2 * f * tt(d))
        x = lp(x * np.minimum(1, tt(d) / 0.004) * np.exp(-tt(d) / 0.12), 2200) * 0.07
        place(arp, x, b * BAR + s * BEAT / 2, 1.0, 0.3 if s % 2 else -0.3)
dl = int(0.45 * SR)
for k, g in enumerate([0.3, 0.15], 1):
    sh = np.zeros_like(arp)
    sh[dl * k:] = arp[:-dl * k]
    arp += sh[:, ::-1] * g if k % 2 else sh * g
send += arp * 0.5

# ---------- light drums: kick on 1 and 3, soft off-beat hats ----------
def kick(d=0.5):
    t = tt(d)
    f = 45 + 80 * np.exp(-t * 30)
    return np.sin(2 * np.pi * np.cumsum(f) / SR) * np.exp(-t * 8)


def hat(d=0.04):
    return hp(rng.standard_normal(int(d * SR)) * np.exp(-tt(d) / 0.01), 7500) * 0.06


for b in range(NBARS):
    t0 = b * BAR
    for q in (0, 2):
        place(drums, kick(), t0 + q * BEAT, 0.55)
        kick_times.append(t0 + q * BEAT)
    for q in range(4):
        place(drums, hat(), t0 + q * BEAT + BEAT / 2, 0.8, 0.3)

# ---------- bass: one held root note per half bar ----------
for b in range(NBARS):
    f = midi(ROOTS[b % 4])
    for h in range(2):
        d = BAR / 2
        x = np.sin(2 * np.pi * f * tt(d)) + 0.12 * np.sin(2 * np.pi * 2 * f * tt(d))
        x = lp(x * np.minimum(1, tt(d) / 0.02) * np.minimum(1, (d - tt(d)) / 0.08) * np.exp(-tt(d) / 1.2), 300) * 0.22
        place(bass, x, b * BAR + h * BAR / 2, 1.0)

# ---------- sidechain ----------
sc = np.ones(N)
for k in kick_times:
    i = int(k * SR)
    d = int(0.35 * SR)
    sc[i:i + d] = np.minimum(sc[i:i + d], 1 - 0.3 * np.exp(-tt(0.35)[: len(sc[i:i + d])] / 0.1))
pad *= sc[:, None]
bass *= sc[:, None]
arp *= (0.5 + 0.5 * sc)[:, None]

# ---------- reverb ----------
ird = 2.8
ir = rng.standard_normal((int(ird * SR), 2)) * np.exp(-tt(ird) / 0.9)[:, None]
ir = lp(ir, 5000)
wet = np.stack([fftconvolve(send[:, c], ir[:, c])[:N] for c in range(2)], axis=1)
wet /= np.max(np.abs(wet)) + 1e-9

mix = pad + arp + bass + drums * 0.9 + fx + wet * 0.12
mix = hp(mix, 30)
mix = mix[: int(DUR * SR)]
fade = np.ones(len(mix))
fade[-int(1.6 * SR):] = np.linspace(1, 0, int(1.6 * SR)) ** 1.5
fade[: int(0.8 * SR)] = np.linspace(0, 1, int(0.8 * SR))
mix *= fade[:, None]
mix = np.tanh(mix * 1.1) / np.tanh(1.1)
rms = np.sqrt(np.mean(mix[int(5 * SR):int(75 * SR)] ** 2))
mix *= 10 ** (-17 / 20) / rms
peak = np.max(np.abs(mix))
if peak > 0.94:
    mix *= 0.94 / peak
print('peak', round(float(np.max(np.abs(mix))), 3), 'rms dB', round(20 * np.log10(np.sqrt(np.mean(mix ** 2))), 1))

import wave
with wave.open('music.wav', 'wb') as w:
    w.setnchannels(2)
    w.setsampwidth(2)
    w.setframerate(SR)
    w.writeframes((mix * 32767).astype('<i2').tobytes())

"""Original soundtrack for the project video, synthesised from scratch (no samples, no third-party music).
100 BPM, one bar = 2.4 s, chords Am F C G. Writes music.wav (44.1 kHz stereo), 81.6 s.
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
HOOK, DNA, NET, GROOVE, BREAK, END = range(0, 4), range(4, 7), range(7, 12), range(12, 27), range(27, 31), range(31, 34)

# ---------- pad ----------
for b in range(NBARS):
    ch = CHORDS[b % 4]
    d = BAR + 0.8
    x = np.zeros(int(d * SR))
    for m in ch + [ch[0] + 12]:
        for det in (-0.08, 0.0, 0.08):
            x += saw(midi(m + det), d, rng.random())
    env = np.minimum(1, tt(d) / 0.5) * np.minimum(1, (d - tt(d)) / 0.8)
    bright = 900 if b in HOOK else 1600 if b in DNA or b in BREAK else 2400
    x = lp(x * env, bright, 2) * 0.045
    g = 0.7 if b in HOOK else 1.0
    place(pad, x, b * BAR, g, -0.25)
    place(pad, np.roll(x, 300), b * BAR, g, 0.25)

# ---------- arp ----------
PATTERN = [0, 1, 2, 3, 2, 1, 2, 3, 0, 1, 2, 3, 2, 3, 1, 2]
for b in range(NBARS):
    if b in HOOK:
        continue
    ch = CHORDS[b % 4]
    tones = [ch[0] + 12, ch[1] + 12, ch[2] + 12, ch[0] + 24]
    vol = 0.55 if b in DNA else 0.4 if b in BREAK else 0.8
    for s in range(16):
        if b in BREAK and s % 2:
            continue
        f = midi(tones[PATTERN[s]])
        d = 0.3
        x = np.sign(np.sin(2 * np.pi * f * tt(d))) * 0.5 + np.sin(2 * np.pi * f * tt(d))
        x = lp(x * np.exp(-tt(d) / 0.07), 2600) * 0.09 * vol
        place(arp, x, b * BAR + s * BEAT / 4, 1.0, 0.35 if s % 2 else -0.35)
# ping-pong delay (dotted eighth)
dl = int(0.45 * SR)
for k, g in enumerate([0.38, 0.2, 0.1], 1):
    sh = np.zeros_like(arp)
    sh[dl * k:] = arp[:-dl * k]
    arp += sh[:, ::-1] * g if k % 2 else sh * g
send += arp * 0.5

# ---------- drums ----------
def kick(d=0.5, pitch=1.0):
    t = tt(d)
    f = (45 + 110 * np.exp(-t * 28)) * pitch
    ph = 2 * np.pi * np.cumsum(f) / SR
    return np.sin(ph) * np.exp(-t * 7) + 0.3 * np.exp(-t * 300) * rng.standard_normal(len(t))


def clap():
    d = 0.35
    n = rng.standard_normal(int(d * SR))
    env = np.zeros(len(n))
    for o in (0, 0.012, 0.024):
        i = int(o * SR)
        env[i:] += np.exp(-tt(d - o) / (0.09 if o == 0.024 else 0.01))[: len(env) - i]
    return bp(n * env, 900, 3200) * 0.35


def hat(d=0.05):
    return hp(rng.standard_normal(int(d * SR)) * np.exp(-tt(d) / 0.012), 7000) * 0.12


for b in range(NBARS):
    t0 = b * BAR
    if b in HOOK:  # heartbeat
        for o in (0, 0.28):
            place(drums, kick(0.4, 0.8), t0 + o, 0.5 if o else 0.75)
        continue
    if b in NET or b in GROOVE or b in END:
        beats = (0, 2) if b in NET else (0, 1, 2, 3)
        for q in beats:
            place(drums, kick(), t0 + q * BEAT, 0.9)
            kick_times.append(t0 + q * BEAT)
    if b in GROOVE or b in END:
        for q in (1, 3):
            c = clap()
            place(drums, c, t0 + q * BEAT, 0.8)
            place(send, c, t0 + q * BEAT, 0.6)
    if b in DNA or b in NET or b in GROOVE or b in END:
        steps = 8 if b in DNA or b in NET else 16
        for s in range(steps):
            g = (0.6 if s % 2 else 1.0) * (0.6 if b in DNA else 1.0)
            place(drums, hat(0.08 if s % 4 == 2 else 0.04), t0 + s * BAR / steps, g, 0.3)

# ---------- bass ----------
for b in range(NBARS):
    if b in HOOK or b in DNA or b in BREAK:
        continue
    f = midi(ROOTS[b % 4])
    for e in range(8):
        d = 0.28
        x = np.sin(2 * np.pi * f * tt(d)) + 0.25 * saw(f * 2, d)
        x = lp(x * np.minimum(1, tt(d) / 0.005) * np.exp(-tt(d) / 0.2), 400) * 0.32
        place(bass, x, b * BAR + e * BEAT / 2, 1.0 if b not in NET else 0.7)

# ---------- fx: risers, impacts, whooshes ----------
def riser(d):
    t = tt(d)
    n = rng.standard_normal(len(t))
    out = np.zeros(len(t))
    seg = int(0.05 * SR)
    for i in range(0, len(t), seg):  # stepped band sweep
        k = i / len(t)
        lo = 300 + 3500 * k ** 2
        out[i:i + seg] = bp(n[i:i + seg + 2000], lo, lo * 1.8)[: len(out[i:i + seg])]
    sweep = np.sin(2 * np.pi * np.cumsum(200 + 1400 * (t / d) ** 2) / SR) * 0.15
    return (out * 0.5 + sweep) * (t / d) ** 2


def impact():
    d = 2.5
    t = tt(d)
    low = np.sin(2 * np.pi * np.cumsum(38 + 40 * np.exp(-t * 6)) / SR) * np.exp(-t * 1.6)
    noise = lp(rng.standard_normal(len(t)), 2500) * np.exp(-t * 5) * 0.5
    return (low + noise) * 0.9


def whoosh(d=0.7):
    t = tt(d)
    n = bp(rng.standard_normal(len(t)), 500, 4000)
    return n * np.sin(np.pi * t / d) ** 2 * 0.35


for start, end in [(7.2, 9.6), (26.4, 28.8), (62.4, 64.8), (72.0, 74.4)]:
    r = riser(end - start)
    place(fx, r, start, 0.5)
    place(send, r, start, 0.3)
for t in (3.4, 9.6, 28.8, 74.4):
    place(fx, impact(), t, 0.8)
    place(send, impact(), t, 0.4)
for t in (16.8, 36.0, 45.6, 64.8):
    place(fx, whoosh(), t - 0.35, 0.9, -0.5)
    place(send, whoosh(), t - 0.35, 0.3)
# soft bell notes in the breakdown
for b in BREAK:
    ch = CHORDS[b % 4]
    for i, m in enumerate([ch[2] + 12, ch[1] + 12, ch[0] + 24]):
        f = midi(m)
        d = 1.6
        x = (np.sin(2 * np.pi * f * tt(d)) + 0.3 * np.sin(2 * np.pi * 2.01 * f * tt(d))) * np.exp(-tt(d) / 0.5) * 0.12
        place(fx, x, b * BAR + i * BEAT, 1.0, [-0.4, 0.4, 0][i])
        place(send, x, b * BAR + i * BEAT, 0.8)
# final chord ring
fin = np.zeros(int(3 * SR))
for m in CHORDS[0] + [69, 76]:
    fin += np.sin(2 * np.pi * midi(m) * tt(3)) * np.exp(-tt(3) / 1.2)
place(fx, fin * 0.08, 79.2, 1.0)
place(send, fin * 0.08, 79.2, 1.0)

# ---------- sidechain ----------
sc = np.ones(N)
for k in kick_times:
    i = int(k * SR)
    d = int(0.35 * SR)
    sc[i:i + d] = np.minimum(sc[i:i + d], 1 - 0.55 * np.exp(-tt(0.35)[: len(sc[i:i + d])] / 0.1))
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
fade[: int(0.05 * SR)] = np.linspace(0, 1, int(0.05 * SR))
mix *= fade[:, None]
mix = np.tanh(mix * 1.4) / np.tanh(1.4)
rms = np.sqrt(np.mean(mix[int(30 * SR):int(60 * SR)] ** 2))
mix *= 10 ** (-15 / 20) / rms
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

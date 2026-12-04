# Project video (LinkedIn / YouTube)

`project_video.mp4`: 82 s, 1080 × 1080, H.264 with AAC audio. Captions are on screen, with no voice-over.

| Time | Scene |
|---|---|
| 0–10 s | Hook: two tumours get the same chemo, and only one disappears |
| 10–17 s | DNA helix: a biopsy carries a readout of about 20,000 genes |
| 17–29 s | WGCNA: genes gather into co-expression modules. The bright nodes and links are the real hub genes from `app/public/bundle/network.json` |
| 29–36 s | Data: 4,305 patients, 24 GEO studies, 8 platforms, leave-one-cohort-out validation |
| 36–46 s | Model: four gene signals, one score, and "what moved the number" (real app output for GSE341672) |
| 46–65 s | Genesis app: a frame-exact screen recording, including a sample the app refuses to score |
| 65–74 s | The locked test: it beat chance but missed the stricter pre-declared target |
| 74–82 s | End card with links note and disclaimer |

The dissolving-tumour, DNA and dataset-card scenes are illustrations. The numbers come from the paper.
The music is synthesised from scratch by `music.py` (pad, soft arpeggio and bass; no drums, build-ups or drops; kept quiet under the captions), so there are no licensing issues.

## Rebuild

Requires Node with Playwright, ffmpeg, Python with numpy and scipy, and `npm install` in `app/`
(for three.js and the built app in `app/dist`).

    # 1. record the app (serve app/dist on port 8765 first: cd app/dist && python3 -m http.server 8765)
    node record_app.js frames_main main
    node record_app.js frames_withheld withheld
    # 2. music
    python3 music.py
    # 3. picture, then add the sound
    node render.js stills 5,20,40      # spot-check frames in stills/
    node render.js video picture.mp4
    ffmpeg -i picture.mp4 -i music.wav -c:v copy -c:a aac -b:a 192k -shortest project_video.mp4

Edit captions and timing in `video.html` (`CAPS`, `HOOK` and the `T` timeline). The recorded
frames and `music.wav` are not committed because they are large and can be regenerated.

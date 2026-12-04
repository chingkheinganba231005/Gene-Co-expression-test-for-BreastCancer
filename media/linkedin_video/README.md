# Project video (LinkedIn)

A 79-second, 1080 × 1080 animated summary of the study, with captions and no voice.
`project_video.mp4` is the finished file.

All numbers come from the paper (`paper/figures/numbers.txt`, Table 1 and Table S1). The gene-rank
bars in scene 03 are labelled as an illustration and do not show real patient data.

To change the text or timing, edit `video.html` (the `CAPS` list and the `S` timeline), then run:

    node render.js stills 12,30,54   # check single frames in stills/
    node render.js video project_video.mp4

You need Node with Playwright and ffmpeg.

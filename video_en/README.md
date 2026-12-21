# English version of the animation

`anim_build2.py` and `render2.py` here are copies of the modules of the same names in the root directory in which the
captions, the titles and the legend are in English; nothing else is changed. To render the video of the 27 moves:

```
mkdir work && cp ../*.py ../chain_frames.pkl ../cert_fig8_2cable.json work/ && cp anim_build2.py render2.py run_en.sh work/
cd work && ./run_en.sh          # nine segments en_seg_A_B.mp4, about 2.5 hours on two cores, resumable
```

Then concatenate the nine segments with `ffmpeg -f concat` (stream copy). The result has 16452 frames (9 min 8 s at 30 fps).

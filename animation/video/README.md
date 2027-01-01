# The programs of the published video

This folder makes the video of the sequence `../../results/moves/fig8_2cable_16moves_merged2.txt`: the (2,-1)-cable of the
figure-eight knot (17 crossings) is changed into the diagram without crossings by 16 four-moves (4 min 59 s, 8971 frames,
1920 x 1080, 30 frames per second, captions in English or in Japanese). The video files are not in the repository.

The folder is complete. It holds all programs of the video and the input data, and no file contains a path of the machine
on which the video was made.

```
bash make_video.sh WORK          # all stages; WORK is a new folder (1 GB)
bash make_video.sh WORK frames   # one stage; the stages before it must have been run
```

| stage | what it makes | time on two cores |
|---|---|---|
| `inputs` | the data of `data/` are copied and unpacked into `WORK` | seconds |
| `chain` | the motion of the curve, part by part: `WORK/raw/part_00.pkl`, ..., `part_17.pkl` | 15 minutes |
| `frames` | captions, pace, views, annotation, the last deformation: `WORK/frames/part_*.pkl` | 3 minutes |
| `check` | the checks of the frames (below) | 10 minutes |
| `render` | the pictures and `WORK/frames/fig8_cable_unknotting_ja.mp4`, `..._en.mp4` | 13 minutes |

Part 0 shows the figure-eight knot and its cable and explains the 4-move. Part k (k = 1, ..., 16) shows the arc moves before
the k-th 4-move and this 4-move. Part 17 is the deformation into a circle after the last 4-move.

## What is needed

Python 3 with numpy, scipy, scikit-image, matplotlib, opencv, cairocffi, networkx, spherogram and imageio-ffmpeg
(`../../requirements.txt`), the program `ffmpeg`, and the font "Noto Sans CJK JP". We used Python 3.13, numpy 2.5.3,
scipy 1.18.1, scikit-image 0.26.0, opencv 5.0.0, cairocffi 1.7.1, matplotlib 3.11.2, spherogram 2.4.1, ffmpeg 6.1.1.
The motion is computed in floating point numbers, so other versions can give frames that differ a little, and then
`chain_bc5.py` can also take another of its settings for a part.

## What was checked (2027-01-01)

The files of this folder were written out of the repository into a new folder, and `make_video.sh` was run there.

- `chain`: the 18 files `raw/part_*.pkl` hold the same frames as those of the run that made the video (16 files are equal
  byte by byte; in the parts 1 and 2 only the encoding of the file differs).
- `frames`: the 18 files `frames/part_*.pkl` are equal byte by byte to the frames of the published video.
- `render`: the 36 video files of the parts are equal to those of the published video, and the video streams of the two
  joined files have the same MD5 sums as the published files (ja `2b864bb2d74dbf92c867a7f3872fb356`, en
  `07d48165cd4c395f3f0214faecad0cb1`; `ffmpeg -i FILE -map 0:v -c copy -f md5 -`).
- The checks: `check16.py`: 54 of 54 diagrams found in this order (on the 9280 frames before the frames after the last
  4-move were made one deformation; the video has 8971 frames). `ud20.py` on the frames of the video: no wrong crossing.
  No frame in which a moving arc meets itself. `px3.py` finds nothing in 15 of the 18 parts; it reports "strand missing" in 46
  frames of part 0 (the scene of the introduction in which the knot is drawn as a band) and in 10 frames of part 5 (a shallow
  crossing right after the 5th 4-move), and in part 17 (the last deformation) "strand missing" 9 times and "no gap" once.

The same comparison was made on the machine of the video with the programs before the paths were changed.

## The input data (`data/`, 11 MB)

- `chain16.pkl`: the sequence as the data of the animation (54 diagrams with labels of the crossings). It is
  `../no_slack/prototype/chain16_merged2.pkl`; `../no_slack/prototype/README.md` tells how it was made from the sequence.
  `rows16.pkl`: for each 4-move, whether the two strands are parallel or antiparallel (made by `../data16.py`).
- `chain_frames.pkl`, `explicit_frames.pkl`: the curves of the first diagrams, from the earlier animations
  (`../../earlier_versions/`, `../../earlier_versions/animation_v21moves/`).
- `first_run/uni_03.pkl.xz`, ..., `uni_10.pkl.xz`: for the parts 3 to 10, the pictures X_0, ..., X_r of the curve before and
  after each of the r arc moves of the part, all with room for the arcs. They come from the first run with the adjustment in
  advance (2026-12-31, night; programs in `../no_slack/chain_2027-01-01/`). For the parts 11 to 16 such pictures are made
  here (`fwd_uni.py`). `first_run/pendway_10.pkl.xz`: the states of the tidying at the end of part 10 (2027-01-01).
- `reference_run/part_11.pkl.xz`, `part_12`, `part_14`, `part_15`, `part_16`: these parts of the run of 2026-12-31 in which
  the curve is tidied after every arc move. `fwd_uni.py` reads from them on which side of the diagram each arc was laid
  (the outer face of every picture), so that the arcs are laid on the same side here.

These files are results of earlier runs of the same programs in their earlier stages. This folder does not make them again.

## The programs

The motion (`chain`):

- `chain_bc5.py W FIRST`: the driver. It makes the parts FIRST, ..., 17 in the folder W and keeps the settings of every part
  in `W/chain.json`. Before a 4-move the diagram is adjusted once, so that the arc moves of the next part need no tidying
  between them. If this fails for a part, the part is made with a tidying after every arc move (in the video: no part with
  arc moves).
- `anim_local.py W K`: one part: the arc moves (each arc is lifted, moved and laid down as a smooth curve), the tidying of
  the neighbourhood, the 4-move. With `anim_tight.py`, `tight.py` (string tension and repulsion), `straight.py` (straight
  motions of the whole curve and the test that the diagram stays the same), `ribbon_ip.py` (the 4-move in place),
  `guided.py`, `dub.py` (curves from circular arcs and segments, for rounded ends of arcs).
- `fwd_uni.py`: a trial of a part without tidying; its pictures X_0, ..., X_r (parts 11 to 16). `facesig.py`: the outer face.
- `union.py`: room for the arcs in all pictures of a part. `switch_ends.py`: the ends of the arcs are laid again.
  `round_pics.py`: every corner of every picture is rounded.
- `backcalc3.py`, `bclib.py`: the way from the end of the part before to the first picture of a part (the adjustment in
  advance).
- Modules of the earlier animations, used by these: `anim21.py`, `anim_explicit.py`, `anim_build2.py`, `band_isotopy.py`,
  `fastgeom.py`, `fourmove.py`, `geom.py`, `move.py`, `move2.py`, `odraw.py`, `quality.py`, `record.py`, `relax2.py`,
  `render2.py`, `ribbon.py`.

The frames (`frames`):

- `explain16.py`: the scene that explains the 4-move. `arcs21.py`, `embed_arcs.py`: the moving arcs as marked pieces of
  the curve. `pace_local.py`, `pace.py`: the number of frames of every motion, and the views (a view changes only while the
  whole curve moves). `annotate22.py`, `swapfill.py`: arrows, colours of the two strands of a 4-move, the words parallel and
  antiparallel.
- `fix_own.py`: frames in which the moving arc meets itself are taken out. `endflow.py`: after the last 4-move, the frames
  are played as one deformation into a circle.

The pictures (`render`): `render22.py` (with `render20.py`, `render2.py`); `render22.py DIR --still K I FILE [en]` writes
the frame I of part K as a picture.

Checks: `check16.py` (with `check_steps.py`): all 54 diagrams of the sequence occur in the frames, in their order.
`ud20.py`: over and under at every crossing of every frame. `px3.py`: the pixels of the pictures along all strands and at
all crossings. `times.py`: the times of the 4-moves. Measurements: `kink_scan.py DIR [degrees]` (corners of the curve),
`end_scan.py DIR RAW` (the ends of the arcs; with `end_gap.py`, `arc_ends.py`), `qscan.py DIR RAW` (distances between strands).

## Settings of the video

They are in `make_video.sh` and in `chain_bc5.py` (`BASE`, `SPEED`, `UENV`). `RPGMIN_K=5:1.3,8:1.3,9:1.3,12:1.3,15:1.3`: in
these parts the end of an arc keeps 1.3 SP from the crossings of the rest of the curve, in the other parts 0.7 SP (SP is the
unit of length of the pictures, 0.02). `WAYDSS`: a straight motion of the whole curve is used only if the strands stay this
far apart on the way. The video was made without this rule; then the parts 15 to 17 were made again with `WAYDSS=1.0`. So
`make_video.sh` calls `chain_bc5.py` twice.

## Differences from the working programs

The programs are those that were run on 2027-01-01, with these changes: the two folders of the work machine are no longer
put on the module path or into file names (all files are read and written in the current folder, and the programs call each
other in the folder of their file); the folders of the earlier runs are `first_run/` and `reference_run/`; `make_video.sh`
has the commands of the working scripts `redo3.sh` and `fin5.sh`; and one message of `chain_bc5.py` was corrected.

import re, numpy as np, imageio_ffmpeg
SEGS = [(1,3),(4,6),(7,9),(10,12),(13,15),(16,18),(19,21),(22,24),(25,27)]
K = 40          # splice after the camera has settled (identical preview frames before)
OLD = 160       # frames of the old 4-move
def frames(v):
    rd = imageio_ffmpeg.read_frames(v); meta = rd.__next__(); w, h = meta['size']
    for b in rd:
        yield np.frombuffer(b, np.uint8).reshape(h, w, 3)
w = imageio_ffmpeg.write_frames('fig8_cable_unknotting_v7.mp4', (1920, 1080), fps=30, quality=None, macro_block_size=8,
                                output_params=['-crf', '27', '-preset', 'medium', '-tune', 'animation', '-pix_fmt', 'yuv420p', '-movflags', '+faststart'])
w.send(None)
total = 0
for a, b in SEGS:
    log = open(f'v11_seg_{a}_{b}.out').read()
    done = {int(m.group(1)): int(m.group(2)) for m in re.finditer(r'step (\d+) done: frames (\d+)', log)}
    starts = {}
    for s in range(a, b + 1):
        starts[s] = (75 if a == 1 else 0) if s == a else done[s - 1]
    splice = {starts[s] + K: s for s in starts}
    skip_until = -1
    for i, fr in enumerate(frames(f'v11_seg_{a}_{b}.mp4')):
        if i < skip_until:
            continue
        if i in splice:
            s = splice[i]
            sc = list(frames(f'fm_{s}.mp4'))
            d = np.abs(sc[K].astype(int) - fr.astype(int)).mean()
            print(f'step {s}: splice at {i}, diff at frame K = {d:.2f}, scene frames {len(sc)}', flush=True)
            for f2 in sc[K:]:
                w.send(np.ascontiguousarray(f2).tobytes()); total += 1
            skip_until = starts[s] + OLD
            continue
        w.send(np.ascontiguousarray(fr).tobytes()); total += 1
w.close()
print('total', total)

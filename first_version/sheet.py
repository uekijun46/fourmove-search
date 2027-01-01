"""usage: python sheet.py video.mp4 out.png start stop step [cols] [width]"""
import sys, imageio_ffmpeg, numpy as np
from PIL import Image
v, out, a, b, st = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
cols = int(sys.argv[6]) if len(sys.argv) > 6 else 4
wid = int(sys.argv[7]) if len(sys.argv) > 7 else 640
want = set(range(a, b, st)); imgs = []
rd = imageio_ffmpeg.read_frames(v); meta = rd.__next__(); w0, h0 = meta['size']
for i, buf in enumerate(rd):
    if i in want:
        fr = np.frombuffer(buf, np.uint8).reshape(h0, w0, 3)
        im = Image.fromarray(fr); im = im.resize((wid, int(wid * im.height / im.width)))
        imgs.append(im)
    if i >= b: break
rows = (len(imgs) + cols - 1) // cols
W, H = imgs[0].size
S = Image.new('RGB', (cols * W, rows * H), 'white')
for k, im in enumerate(imgs):
    S.paste(im, ((k % cols) * W, (k // cols) * H))
S.save(out); print(len(imgs))

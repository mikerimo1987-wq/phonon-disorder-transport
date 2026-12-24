"""Bundle the reference fields and all ensemble traces into a local HTML file."""
import base64
import io
import json
from publish import CASES, ROOT, read, matrix, np, plt, LinearSegmentedColormap

fields = np.load(ROOT/'fields.npz')
hist = read('history')
cmap = LinearSegmentedColormap.from_list('sites',['#153452','#2779a0','#f5f5ed','#f6b54b','#9c351d'])
payload = {}
for name in CASES:
    images = {}
    for t in [4,12,36]:
        buf = io.BytesIO()
        plt.imsave(buf,fields[f'{name}_{t}'],cmap=cmap,origin='lower',vmin=.1,vmax=.9,format='png')
        images[t] = base64.b64encode(buf.getvalue()).decode()
    data = {k:matrix(hist,name,k)[1].tolist() for k in ['alignment','energy','scale','sd']}
    payload[name] = dict(images=images, data=data)
html = open('docs/viewer.html',encoding='utf8').read()
(ROOT/'Explorer.html').write_text(html.replace('/*DATA*/null',json.dumps(payload)),encoding='utf8')

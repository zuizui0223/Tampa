# Jacobsen et al. Figs 14 & 15, PDF page images at 987x1401.
from PIL import Image
import numpy as np
import sys
for p,x0,bar,a,b in [(25,273,697,100/47,20/38),(26,294,725,200/47,50/47)]:
 im=np.asarray(Image.open(sys.argv[p-24]).convert('RGB'),float)
 print(im.shape)
 def decode(y,scale):
  palette=im[y-64:y+65,bar,:]
  field=im[y-64:y+65,x0+4:x0+386,:]
  idx=np.argmin(((field[:,:,None,:]-palette)**2).sum(3),axis=2)
  return (64-idx)*scale
 D=decode(226,a)-decode(420 if p==25 else 421,b)
 for trim in [0,3,6]:
  fx=D[trim:129-trim].mean(0)*.30
  print(p,trim,[round(float(np.abs(t).max()),2) for t in np.array_split(fx,4)])

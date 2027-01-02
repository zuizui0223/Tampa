import requests,fitz,base64,io,hashlib
from PIL import Image
u="https://repository.gatech.edu/server/api/core/bitstreams/8961a65d-0e86-4efb-a5f5-0dbcdf667983/content"
r=requests.get(u,timeout=60);r.raise_for_status()
doc=fitz.open(stream=r.content,filetype='pdf')
print('AUD sha',hashlib.sha256(r.content).hexdigest())
for i in range(16,18):
 p=doc[i]; print('AUD page',i,p.get_text()[:56].replace('\n',' '))
 pix=p.get_pixmap(matrix=fitz.Matrix(1.25,1.25),colorspace=fitz.csGRAY)
 im=Image.frombytes('L',(pix.width,pix.height),pix.samples)
 im=im.crop((85,85,670,690));buf=io.BytesIO();im.save(buf,format='JPEG',quality=62)
 data=base64.b64encode(buf.getvalue()).decode()
 for j in range(0,len(data),4000):print('PAGE',i,data[j:j+4000])

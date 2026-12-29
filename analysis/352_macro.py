import requests,zipfile,io,base64
for i in (1294262,1294263,1294259,1294266,58329,38441,3506165,2325795):
    try:
        r=requests.get('https://datadryad.org/downloads/file_stream/'+str(i),timeout=45)
        print('SOURCE',i,r.status_code,len(r.content),r.content[:60])
        if r.ok and len(r.content)<200000:
            print('DATA',i,base64.b64encode(r.content).decode())
        if r.ok and i==3506165:print(zipfile.ZipFile(io.BytesIO(r.content)).namelist()[:80])
    except Exception as e:print(type(e))

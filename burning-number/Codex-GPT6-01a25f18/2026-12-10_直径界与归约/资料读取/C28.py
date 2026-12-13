import zipfile
f='E:/夜/bnc-steps50-63-delta-20261124.zip'
with zipfile.ZipFile(f) as z:
 p=next(i for i in z.infolist() if '62' in i.filename and i.filename.endswith('.txt'))
 t=z.read(p).decode('utf-8-sig')
 print(t[t.index('三、'):t.index('五、')])

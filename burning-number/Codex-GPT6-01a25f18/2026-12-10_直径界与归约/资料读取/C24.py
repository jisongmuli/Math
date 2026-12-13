import zipfile
for f in ('E:/夜/bnc_winwin_step33.zip','E:/夜/bnc-steps50-63-delta-20261124.zip'):
 with zipfile.ZipFile(f) as z:
  for i in z.infolist():
   if f.endswith('step33.zip') and i.filename.endswith(('.md','.txt')):
    print(i.filename,z.read(i).decode('utf-8-sig',errors='replace')[:12000])
   elif ('62' in i.filename or '61' in i.filename) and i.filename.endswith(('.md','.txt')): print(i.filename,i.file_size)

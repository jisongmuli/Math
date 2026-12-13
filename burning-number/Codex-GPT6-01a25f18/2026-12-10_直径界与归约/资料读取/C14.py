import io, pathlib, zipfile, bisect
base=pathlib.Path('E:/夜')
parts=sorted(base.glob('bnc-all-results.zip.part[0-9][0-9]'))
class SplitFile(io.RawIOBase):
    def __init__(self, parts):
        self.parts=[p.open('rb') for p in parts]
        self.boundaries=[0]
        for p in parts:
            self.boundaries.append(self.boundaries[-1]+p.stat().st_size)
        self.off=0
    def readable(self): return True
    def seekable(self): return True
    def tell(self): return self.off
    def seek(self, off, whence=0):
        self.off=off if whence==0 else (self.off if whence==1 else self.boundaries[-1])+off
        if self.off<0: raise ValueError('negative offset')
        return self.off
    def readinto(self, b):
        read=0
        target=min(len(b), self.boundaries[-1]-self.off)
        while read<target:
            i=bisect.bisect_right(self.boundaries,self.off)-1
            f=self.parts[i]
            f.seek(self.off-self.boundaries[i])
            chunk=min(target-read,self.boundaries[i+1]-self.off)
            n=f.readinto(memoryview(b)[read:read+chunk])
            self.off+=n
            read+=n
            if n==0: break
        return read
    def close(self):
        for f in self.parts: f.close()
        super().close()
def fix(n): 
    try: return n.encode('cp437').decode('utf8')
    except UnicodeError: return n
with io.BufferedReader(SplitFile(parts)) as stream, zipfile.ZipFile(stream) as z:
    for t in z.infolist():
        n=fix(t.filename)
        if n.startswith('bnc-all-results/02-audits/') and n.count('/')<=3 and n.endswith(('.md','.txt','.zip')):
            print(n,t.file_size)
    p=next(t for t in z.infolist() if t.filename.endswith('previous_steps1-172.zip'))
    f=io.BytesIO(z.read(p))
    with zipfile.ZipFile(f) as q:
        for i in q.infolist():
            if 'previous' in i.filename or '/step' in i.filename.lower() and i.filename.count('/')<3: print(fix(i.filename),i.file_size)

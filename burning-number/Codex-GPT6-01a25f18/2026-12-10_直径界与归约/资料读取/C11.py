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
def clean(n): 
    try: return n.encode('cp437').decode('utf8')
    except (UnicodeError,LookupError): return n
with io.BufferedReader(SplitFile(parts)) as stream, zipfile.ZipFile(stream) as z:
    for info in z.infolist():
        n=clean(info.filename)
        if '/step173/' in n and n.endswith('.txt'):
            print(n,info.file_size)
            if n.endswith('README.txt') or '研究报告' in n:
                print(z.read(info).decode('utf-8-sig',errors='replace')[:8000])
        if n.endswith('previous_steps1-172.zip'): print(n,info.file_size)
    for info in z.infolist():
        n=clean(info.filename)
        if '/05-line-B2/' in n and any(f'/step{s}/' in n for s in (42,47)) and n.endswith(('.txt','.md')): print(n,info.file_size)

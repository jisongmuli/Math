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
        if '/step173/' in n and n.endswith('第173步研究报告.txt'):
            ls=z.read(t).decode('utf-8-sig').splitlines()
            for i,line in enumerate(ls):
                if line and (line.split(' ',1)[0].rstrip('.').isdigit() or '最大深度 k+1' in line or '2k+1' in line):print(i+1,line[:500])
        if '/step173/' in n and n.endswith('第173步路线笔记.txt'): print(z.read(t).decode('utf-8-sig')[-6500:])

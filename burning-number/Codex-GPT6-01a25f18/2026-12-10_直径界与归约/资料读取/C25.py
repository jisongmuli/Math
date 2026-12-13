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
wanted=('06-line-G/step01/README.md','06-line-G/step28/README.md','05-line-B2/step1/tree_selection/README.md')
with io.BufferedReader(SplitFile(parts)) as stream, zipfile.ZipFile(stream) as z:
    for i in z.infolist():
        if any(i.filename.endswith(n) for n in wanted):
            print(i.filename,z.read(i).decode('utf-8-sig',errors='replace')[:4000])
with zipfile.ZipFile('E:/夜/bnc-steps50-63-delta-20261124.zip') as z:
    for i in z.infolist():
        if '62' in i.filename and i.filename.endswith('.txt'):
            body=z.read(i).decode('utf-8-sig',errors='replace')
            print(body[:1600])
            for l in body.splitlines():
                if '1/3' in l or '误差' in l or '分块' in l or '阶段' in l or '定理' in l:
                    print(l[:400])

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
import re
def fix(n):
    try: return n.encode('cp437').decode('utf8')
    except UnicodeError: return n
pull=set([62,74,91,92])
with io.BufferedReader(SplitFile(parts)) as stream, zipfile.ZipFile(stream) as z:
    payload=z.read(next(t for t in z.infolist() if t.filename.endswith('previous_steps1-172.zip')))
while pull and payload:
    with zipfile.ZipFile(io.BytesIO(payload)) as z:
        prev=None
        matches=set()
        if any('step121' in t.filename for t in z.infolist()):
            for t in z.infolist():
                if t.filename.endswith('.zip'): print(fix(t.filename),t.file_size)
            break
        for t in z.infolist():
            n=fix(t.filename)
            match=re.search(r'(?:/step|^step)(\d+)[^/]*/',n)
            step=int(match.group(1)) if match else None
            if step in pull and n.endswith(('.txt','.md')) and '路线笔记' in n:
                print(n,t.file_size)
                body=z.read(t).decode('utf-8-sig',errors='replace')
                print(body[:5200])
                matches.add(step)
            if n.endswith('.zip') and ('previous' in n or 'original_steps' in n or '累计成果' in n or '全部成果' in n or '截至第' in n): 
                if prev is None or t.file_size>prev.file_size: prev=t
        pull-=matches
        if not prev: print('nosequence',len(payload),[fix(t.filename) for t in z.infolist() if t.filename.endswith('.zip')][:15]);break
        payload=z.read(prev)

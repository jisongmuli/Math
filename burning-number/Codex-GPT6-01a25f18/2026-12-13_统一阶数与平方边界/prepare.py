"""Local modifications of the two C++ engines supplied in the 195-vertex archive."""
from pathlib import Path
import sys
from itertools import combinations
source=Path('../../codex/proof')
def edit(name,mods):
    text=(source/(name+'.cpp')).read_text(encoding='utf-8')
    for a,b in mods:
        assert a in text,a
        text=text.replace(a,b)
    Path(name+'196.cpp').write_text(text,encoding='utf-8')
edit('layers',[('195','196'),('for(int j=1;2*j<=e;j++)for','for(int j=1;2*j<=e;j++)if(j!=25&&e-j!=25)for')])
edit('terminal',[('195','196'),('194','195'),('91','98'),('90','97'),('<=25','<=26')])
Path('ban.txt').write_text('26 0\n27 1\n')

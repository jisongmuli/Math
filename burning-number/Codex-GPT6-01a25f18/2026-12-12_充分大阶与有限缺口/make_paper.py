from pathlib import Path
import re,subprocess,sys,os
import pypandoc,typst,pymupdf as fitz
from reportlab.pdfgen import canvas
from reportlab.lib.pagesizes import A4
from reportlab.lib.colors import HexColor
from io import BytesIO

root=Path(__file__).resolve().parent
os.chdir(root)
tmp=root/'tmp'/'pdfs'
tmp.mkdir(parents=True,exist_ok=True)
name='充分大阶连通图的燃烧数精确上界'
src=Path('论文源稿.md').read_text(encoding='utf8')
src=src.split('**摘要**',1)[1]
src='**摘要**'+src
src=src.replace(r'\mathbf1',r'\mathbf{1}').replace(r'\mathbf 1',r'\mathbf{1}').replace(r'\mathbb Z',r'\mathbb{Z}').replace(r'\sum_{U_0}',r'\sum_{i\in U_0}')
src=src.replace(r'\frac1d',r'\frac{1}{d}').replace(r'\tfrac12',r'\frac{1}{2}').replace(r'\tfrac{1}{2}',r'\frac{1}{2}')
src=src.replace(r'\lceil\sqrt n\rceil',r'\lceil\sqrt{n}\rceil')
src=src.replace('\\ll k/12','< k/100')
def convert(txt):
    p=subprocess.run([pypandoc.get_pandoc_path(),'-f','markdown-raw_tex+tex_math_dollars-smart','-t','typst','--wrap=none'],input=txt.encode('utf-8'),capture_output=True,check=True)
    if p.stderr:print('PANDOC',p.stderr.decode('utf-8')[:2000])
    return p.stdout.decode('utf-8').replace('\r','')
s=convert(src).replace(' sect ',' ∩ ')
(tmp/'raw.typ').write_text(s,encoding='utf8')
preamble=r'''#set document(title: "充分大阶连通图的燃烧数精确上界", author: "燃烧数猜想研究组 · 研究预稿", date: datetime(year: 2026, month: 12, day: 12))
#let navy = rgb("#142a40")
#let teal = rgb("#106763")
#let dim = rgb("#536475")
#let sans = ("Noto Sans SC", "Microsoft YaHei")
#set page(paper:"a4", margin: (top: 24mm, bottom: 22mm, left: 24mm, right: 24mm),
  header: context {
    if counter(page).get().first() > 1 {
      set text(font:sans, size:8.5pt, fill: dim)
      [图论 #h(4pt) / #h(4pt) 研究预稿 #h(1fr) 充分大阶连通图的燃烧数精确上界]
      v(3pt)
      line(length:100%,stroke:0.42pt+rgb("#afc4c4"))
    }
  },
  footer: context {
    set text(font:sans,size:8.3pt,fill:dim)
    line(length:100%,stroke:0.45pt+rgb("#b2c4c6"))
    v(3pt)
    [2026 年 12 月 12 日 #h(1fr) #text(fill:teal, weight:"bold")[#counter(page).display("1")] #h(2pt) / #h(2pt) #counter(page).final().first()]
  })
#set text(lang:"zh", region:"CN",font:("Libertinus Serif", "Noto Serif SC", "SimSun"), size:10.85pt,fill:rgb("#1b2934"))
#set par(justify:true,leading:0.85em,spacing:1.13em)
#set list(indent: 1em,body-indent:0.45em,spacing:0.65em)
#show strong: set text(fill:navy,weight:"bold")
#show math.equation: set text(font: "New Computer Modern Math",size:11.15pt, fill:navy)
#show math.equation.where(block:true): set block(above:0.94em,below:0.94em,breakable:false)
#show link: set text(fill:teal)
#show heading.where(level:2): it => {
  block(above:1.45em,below:0.83em,sticky:true)[#text(font:sans,fill:navy,weight:"bold",size:14.8pt)[#it.body]]
}
#show heading.where(level:3): it => {
  block(above:1.2em,below:0.7em,sticky:true)[#text(font:sans,fill:teal,weight:"bold",size:11.7pt)[#it.body]]
}
#align(center)[
#text(font:sans,fill:teal,size:9pt,tracking:1pt)[图论研究预稿  ·  2026 年 12 月 12 日]
#v(6pt)
#text(size:21pt,fill:navy,weight:"bold")[充分大阶连通图的燃烧数精确上界]
#v(6pt)
#line(length:100%,stroke:0.85pt+teal)
]
#v(2pt)
'''
preamble=preamble.replace("燃烧数猜想研究组 · 研究预稿","Codex · 研究预稿")
s=re.sub(r'^<[^\n]+>\s*\n', '',s,flags=re.M)
s=s.replace("== 附录 A","#pagebreak(weak:true)\n== 附录 A")
s=s.replace('== 7　','#pagebreak(weak:true)\n== 7　')
s=s.replace("== 参考文献","#v(6pt)\n== 参考文献")
s=s.replace("== 附录 A　","#set par(leading:0.735em,spacing:1.00em)\n== 附录 A　")
for index in ("4","13"):
    s=s.replace('== '+index+'　','#pagebreak(weak:true)\n== '+index+'　')
s=s.replace("== 参考文献","#set par(leading:0.98em,spacing:1.3em)\n== 参考文献")
s=s.replace('=== 1.1　','#pagebreak(weak:true)\n=== 1.1　')
s=re.sub(r'(?m)^(#strong\[定理 1.*)$',r'#block(width:100%,fill:rgb("#f0f6f6"),stroke:(left:1.5pt+teal),inset:(x:10pt,y:7pt),above:9pt,below:9pt)[\1]',s)
text=preamble+'\n'+s
out=Path(name+'.typ')
out.write_text(text,encoding='utf-8')
try:
    pdf,warn=typst.compile_with_warnings(str(out))
    for w in warn[:10]:print(str(w),getattr(w,'diagnostic','')[:220])
except Exception as e:
    print(type(e), str(e)[:800],getattr(e,'diagnostic','')[:1500])
    raise
pdfbase=fitz.open(stream=pdf,filetype='pdf')
# Embed the folio graphics as vectors without rasterizing type.
for n,p in enumerate(pdfbase):
    pic=BytesIO()
    cv=canvas.Canvas(pic,pagesize=A4)
    cv.setFillColor(HexColor('#116662'))
    cv.rect(15.5*72/25.4,A4[1]-22.9*72/25.4,1.6,9.8,stroke=0,fill=1) if n else None
    cv.showPage()
    cv.save()
    if n:
        with fitz.open(stream=pic.getvalue(),filetype='pdf') as accessory:
            p.show_pdf_page(p.rect,accessory,0)
outpdf=Path(name+'.pdf')
pdfbase.save(outpdf,garbage=4,deflate=True)
print('page count',len(pdfbase),'bytes',outpdf.stat().st_size)
from PIL import Image
for st in range(0,len(pdfbase),6):
    contact=Image.new('RGB',(1248,1180),'#d1d4d6')
    for j in range(st,min(st+6,len(pdfbase))):
        p=pdfbase[j]
        png=p.get_pixmap(matrix=fitz.Matrix(1.45,1.45),alpha=False)
        img=Image.frombytes('RGB',(png.width,png.height),png.samples)
        img.save(tmp/f'page{j+1}.png')
        img.thumbnail((411,583))
        contact.paste(img,((j-st)%3*416+2,(j-st)//3*590+2))
        words=[t for t in p.get_text('blocks') if t[1]>45 and t[1]<790]
        bad=[t for t in words if t[0]<58 or t[2]>538]
        print(j+1,len(p.get_text()),words[0][4][:24].strip(),words[-1][4][-24:].strip().replace('\n','/'), 'overflow:',[(int(t[0]),int(t[2])) for t in bad][:4])
    contact.save(tmp/f'sheet{st//6}.png')

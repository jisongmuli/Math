from pathlib import Path
import os,subprocess, re
from docx import Document
from docx.shared import Pt, Inches, RGBColor
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.enum.text import WD_ALIGN_PARAGRAPH
import zipfile
from lxml import etree as ET
root=Path(__file__).resolve().parent
os.chdir(root)
tmp=Path('tmp/word')
tmp.mkdir(parents=True,exist_ok=True)
source=Path('论文源稿.md').read_text(encoding='utf8')
title=source.splitlines()[0][2:]
source=source.split('\n',1)[1].strip()
source=re.sub(r'(?m)^## ', '# ', source)
source=re.sub(r'(?m)^### ', '## ', source)
source=source.replace(r'\mathbf1',r'\mathbf{1}').replace(r'\mathbf 1',r'\mathbf{1}').replace(r'\mathbb Z',r'\mathbb{Z}').replace(r'\sum_{U_0}',r'\sum_{i\in U_0}')
source=source.replace(r'\tfrac12',r'\frac{1}{2}').replace(r'\ll k/12','< k/100')
source=re.sub(r'(?m)^\$\$\n([^\n]*(?:\n(?!\$\$)[^\n]*)*)\n\$\$$',r'\n$$\1$$\n',source)
for i,fn in enumerate([
'Anthony Bonato, Jeannette Janssen, and Elham Roshanbin, “[How to Burn a Graph](https://arxiv.org/abs/1507.06524),” Internet Mathematics (2016).',
'Sergey Norin and Jérémie Turcotte, “[The Burning Number Conjecture Holds Asymptotically](https://doi.org/10.1016/j.jctb.2024.05.003),” Journal of Combinatorial Theory, Series B 168 (2024), 208–235.',
'Qi Wu and Yong Lu, “[Exact Random Covers of Metric Trees](https://arxiv.org/html/2608.18967),” arXiv:2608.18967v1 (2026), Theorem 1.3 and Lemma 2.18.'
],1):
    if i==1: fragment='的燃烧数猜想 [1] 断言'
    elif i==2: fragment='渐近上界 $(1+o(1))\\sqrt n$。'
    else: fragment='本文用到 Wu 与 Lu [3] 的下列两个结果。'
    if i==1:
        fragment='均满足 $b(G)\\le\\lceil\\sqrt n\\rceil$。'
    assert fragment in source
    source=source.replace(fragment,fragment+'^['+fn+']',1)
p=subprocess.run([os.environ.get('PND','pandoc'),'-f','markdown-raw_tex+tex_math_dollars-smart','--to','docx','-o',str(tmp/'base.docx')],input=source.encode(),capture_output=True,check=True)
if p.stderr:print(p.stderr.decode()[:1600])
d=Document(tmp/'base.docx')
sec=d.sections[0]
sec.page_width=Inches(8.5);sec.page_height=Inches(11)
sec.left_margin=sec.right_margin=sec.top_margin=sec.bottom_margin=Inches(1)
sec.footer_distance=Inches(.47)
sec.header_distance=Inches(.45)
for sty in list(d.styles):
    if not hasattr(sty,'font'): continue
    heading=sty.name.startswith('Heading') or sty.name=='Title'
    sty.font.name='Times New Roman'
    sty.font.size=Pt(18 if sty.name=='Title' else 15 if sty.name=='Heading 1' else 13 if heading else 10 if sty.name in ('Footnote Text','Footer','Header') else 12)
    if sty.type==1 or heading:
        sty.font.color.rgb=RGBColor.from_string("000000")
    rf=sty.element.get_or_add_rPr().rFonts
    if rf is not None:
        for a in list(rf.attrib):
            if "theme" in a.lower(): del rf.attrib[a]
        rf.set(qn('w:eastAsia'),'黑体' if heading else '宋体')
    if heading:
        sty.font.bold=True
        sty.font.italic=False
    if sty.type!=1: continue
    for el in sty.element.xpath('./w:pPr/w:pBdr'): el.getparent().remove(el)
    pf=sty.paragraph_format
    pf.line_spacing=1.10
    pf.space_before=Pt(12 if heading else 0)
    pf.space_after=Pt(6 if sty.name!='Footnote Text' else 2)
    pf.keep_with_next=heading
    pf.keep_together=heading
    pf.widow_control=True
for p in d.paragraphs:
    if p.style.name.startswith('Heading'):
        p.paragraph_format.keep_with_next=True
    if p._p.xpath('./m:oMathPara'):
        p.paragraph_format.keep_together=True
        p.alignment=WD_ALIGN_PARAGRAPH.CENTER
        if p._p.getprevious() is not None and p._p.getprevious().tag==qn('w:p'):
            from docx.text.paragraph import Paragraph
            Paragraph(p._p.getprevious(),p._parent).paragraph_format.keep_with_next=True
    if p.text.startswith('[1]') or p.text.startswith('[2]') or p.text.startswith('[3]'):
        p.paragraph_format.keep_together=True
subtitle=d.paragraphs[0]
subtitle.alignment=WD_ALIGN_PARAGRAPH.CENTER
subtitle.paragraph_format.keep_with_next=True
for r in subtitle.runs:r.font.size=Pt(10.5);r.bold=False
t=subtitle.insert_paragraph_before(title,style='Title')
t.paragraph_format.space_before=Pt(0)
t.alignment=WD_ALIGN_PARAGRAPH.CENTER
f=sec.footer.paragraphs[0]
f.alignment=WD_ALIGN_PARAGRAPH.CENTER
field=OxmlElement('w:fldSimple');field.set(qn('w:instr'),'PAGE');f._p.append(field)
d.core_properties.title=title
d.core_properties.author='Codex'
d.core_properties.subject='图论研究预稿，2026年12月12日'
d.core_properties.keywords="燃烧数, 图论, 闭球覆盖"
d.save(title+'.docx')
with zipfile.ZipFile(title+'.docx') as z:
    doc=ET.fromstring(z.read('word/document.xml'))
    plain=''.join(doc.itertext())
    print('native equations:',len(doc.findall('.//'+qn('m:oMath'))),'footnotes:',len(doc.findall('.//'+qn('w:footnoteReference'))),'raw math markers:',plain.count('$'))
    assert '$' not in plain and len(doc.findall('.//'+qn('m:oMath')))>500

"""Typeset the accompanying proof on Windows with ReportLab and Cambria."""
from pathlib import Path
import re
import sys
from html import escape
from reportlab.pdfgen import canvas
from reportlab.lib import colors
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.styles import ParagraphStyle
from reportlab.platypus import Paragraph

src=Path(__file__).with_name('a380494-64151-proof.txt')
target=Path(sys.argv[1])
for name,file,index in [('Text','cambria.ttc',0),('Math','cambria.ttc',1),
                        ('Strong','cambriab.ttf',0),('Sans','calibri.ttf',0),
                        ('Label','calibrib.ttf',0)]:
    pdfmetrics.registerFont(TTFont(name,'C:/Windows/Fonts/'+file,subfontIndex=index))
pages=src.read_text(encoding='utf-8').strip()[2:].split('\n# ')
ink='#162C42';body='#203144';green='#096961';gray='#475F70';pale='#E9F4F1';rule='#C5DAD9'
W,H=612,832
left=48;width=W-2*left
pdf=canvas.Canvas(str(target),pagesize=(W,H),pageCompression=1)
pdf.setTitle('A prime inversion in OEIS A380494')
pdf.setSubject('Computer-assisted proof that 64153 occurs before 64151')
pdf.setAuthor('A380494 research notes')
def color(s):return colors.HexColor(s)
def line(x,y,x2,co=rule):
    pdf.setStrokeColor(color(co));pdf.setLineWidth(.65);pdf.line(x,y,x2,y)
def txt(x,y,s,font='Sans',size=10,co=ink,right=False):
    pdf.setFillColor(color(co));pdf.setFont(font,size)
    (pdf.drawRightString if right else pdf.drawString)(x,y,s)
def material(s):
    s=escape(s)
    for _ in range(2):
        s=re.sub(r'\^\{([^{}]+)\}',r'<super>\1</super>',s)
        s=re.sub(r'_\{([^{}]+)\}',r'<sub>\1</sub>',s)
    assert '^{' not in s and '_{' not in s
    return s
def flow(rows,sz,draw):
    y=H-67
    for k,(tag,s) in enumerate(rows):
        if tag=='|':
            top=y-2
            for j,row in enumerate(s):
                h=16.0
                if draw:
                    pdf.setFillColor(color(ink if j==0 else (pale if j%2 else '#F6F9FA')))
                    pdf.rect(left,top-h,width,h,stroke=0,fill=1)
                    for col,item in enumerate(row.split(' / ')):
                        txt(left+width*(col+1)/3-24,top-11.7,item,'Label' if j==0 else 'Sans',10.4,
                            '#FFFFFF' if j==0 else ink,True)
                top-=h
            y=top-7
            continue
        if tag=='@':
            title,url=s.split(' / ')
            if draw:
                txt(left,y-9,title,'Label',10.8,green)
                pdf.linkURL(url,(left,y-12,left+pdfmetrics.stringWidth(title,'Label',10.8),y+2),relative=0)
            y-=14
            continue
        fs=sz
        font='Text';co=body;ld=sz*1.36;before=0;after=7.5;indent=0;align=0
        if tag=='#':
            font='Strong';fs=23 if k==0 else 20;ld=fs*1.13;co=ink;after=14
            while pdfmetrics.stringWidth(s,font,fs)>width and fs>18:
                fs-=.5;ld=fs*1.13
        elif tag=='##':
            font='Label';fs=sz+2.1;ld=fs*1.17;co=green;before=4;after=3.5
        elif tag=='!':
            font='Strong';fs=18;ld=23;co=green;before=1;after=11;indent=14
        elif tag=='%':
            font='Sans';fs=sz-.4;ld=fs*1.22;co=gray;after=9
        elif tag=='>':
            font='Math';fs=sz+.1;co=ink;ld=sz*1.35;indent=3;align=1;after=7.4
        def para(fs):
            return Paragraph(material(s),ParagraphStyle('t',fontName=font,fontSize=fs,textColor=color(co),
                            leading=ld,alignment=align,splitLongWords=0,allowWidows=1,allowOrphans=1))
        p=para(fs);_,h=p.wrap(width-2*indent,H)
        if tag=='>':
            while h>ld*1.1 and fs>9.3:
                fs-=.18
                p=para(fs);_,h=p.wrap(width-2*indent,H)
        y-=before
        if tag=='!':
            y-=10
            if draw:
                pdf.setFillColor(color(pale));pdf.roundRect(left,y-h-9,width,h+19,5,stroke=0,fill=1)
        if draw:
            p.drawOn(pdf,left+indent,y-h)
            if tag=='>' and h>ld*1.1: print('split formula',s)
            if any(x[0]<-0.1 for x in p.blPara.lines if isinstance(x,tuple)):print('wide',s)
        y-=h+after+(10 if tag=='!' else 0)
    return y
for no,page in enumerate(pages,1):
    rows=[]
    for s in ('# '+page).splitlines():
        tag=''
        for mark in ('##','#','!','%','>','|','@'):
            if s.startswith(mark+' '):tag=mark;s=s[len(mark)+1:];break
        if tag=='|':
            if rows[-1][0]!='|':rows.append((tag,[]))
            rows[-1][1].append(s)
        else:rows.append((tag,s))
    fs=12.55
    while flow(rows,fs,False)<51 and fs>9.75:fs-=.1
    txt(left,H-35,'NUMBER THEORY     /     OEIS A380494','Label',10,green)
    txt(W-left,H-35,'PRIME ORDER     ·     H2','Label',10,gray,True)
    line(left,H-45,W-left)
    bottom=flow(rows,fs,True)
    print('page',no,'size',round(fs,2),'bottom',round(bottom,1))
    assert bottom>=46
    line(left,43,W-left)
    txt(left,27,'A prime inversion in OEIS A380494     /     Computer-assisted proof','Sans',9.5,gray)
    txt(W-left,27,f'{no:02d}    /    {len(pages)}','Label',9.5,green,True)
    pdf.bookmarkPage('p'+str(no))
    pdf.addOutlineEntry(rows[0][1],'p'+str(no),level=0)
    pdf.showPage()
pdf.save()

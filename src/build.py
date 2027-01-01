import typst,fitz
try: typst.compile('main.typ',output='双曲匹配XVI_分组矩与等权耦合.pdf')
except typst.TypstError as e: print(e.diagnostic[:1800]);raise SystemExit(1)
d=fitz.open('双曲匹配XVI_分组矩与等权耦合.pdf')
for p in d:
 lines=[b for b in p.get_text('blocks') if 45<b[1]<790]
 print(p.number+1,len(lines),round(max([b[3] for b in lines],default=0)),''.join(b[4] for b in lines)[:21])

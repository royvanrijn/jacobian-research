import re, sys, json, os
FIELDS=['Level','Weight','Char','BaseDeg','ChiOrd','ChiCond','ChiIdx','AlgFieldDeg','ResD','Dim','GorDef','EmbDim','NilO','NumGen','Image','Poly']
def parse_file(path):
    txt=open(path).read()
    txt=re.sub(r'//[^\n]*','',txt)
    recs=[]; pos=0
    ins=[m for m in re.finditer(r'Append\(~LoadIn,\s*<(.*?)>\);',txt,re.S)]
    rels=[m for m in re.finditer(r'Append\(~LoadInRel,\s*<(.*?)>\);',txt,re.S)]
    assert len(ins)==len(rels),(path,len(ins),len(rels))
    for a,b in zip(ins,rels):
        body=a.group(1)
        mm=re.match(r'\s*(.*?),\s*"([^"]*)",\s*Polynomial\(\\\[(.*?)\]\)\s*$',body,re.S)
        nums=[int(x) for x in mm.group(1).replace('\n',' ').split(',')]
        rec=dict(zip(FIELDS,nums+[mm.group(2),mm.group(3)]))
        between=txt[a.end():b.start()]
        f=re.search(r'hKi := GF\((\d+)(?:,\s*(\d+))?\);',between)
        rec['p']=rec['Char']; rec['k']=int(f.group(2) or 1) if f else None
        rl=[]
        for r in re.finditer(r'<\s*(\d+),\s*(\d+),\s*\[\s*GF\([^)]*\)\s*\|(.*?)\]\s*>',b.group(1),re.S):
            ents=[e.strip() for e in r.group(3).replace('\n',' ').split(',') if e.strip()!='']
            rl.append((int(r.group(1)),int(r.group(2)),ents))
        rec['rels']=rl; rec['file']=os.path.basename(path)
        recs.append(rec)
    return recs
if __name__=='__main__':
    d=sys.argv[1]; allr=[]
    for fn in sorted(os.listdir(d)):
        if fn.startswith('p_') or fn=='exampleA5': allr+=parse_file(os.path.join(d,fn))
    json.dump(allr,open(sys.argv[2],'w'))
    print(len(allr),'records;', sum(1 for r in allr if r['rels']),'with relations')
    import collections
    print(collections.Counter((r['p'],r['ResD']) for r in allr).most_common(12))
    print('max NilO',max(r['NilO'] for r in allr),'max EmbDim',max(r['EmbDim'] for r in allr),'max Dim',max(r['Dim'] for r in allr))
    print('Dim 18:',[(r['Level'],r['p'],r['ResD'],r['EmbDim'],r['NilO'],r['GorDef'],r['file']) for r in allr if r['Dim']==18])

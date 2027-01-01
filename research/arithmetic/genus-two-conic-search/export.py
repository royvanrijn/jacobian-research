"""Collect the completed runs into portable data, including all point witnesses."""
import json, subprocess, re, sys, math
from pathlib import Path
from ast import literal_eval

def rows(path):
    return [list(map(int,l.split())) for l in path.read_text().splitlines() if l.strip()]

def write(file,data):
    with open(file,'w') as stream:
        for obj in data:
            stream.write(json.dumps(obj,separators=(',',':'))+'\n')

def certificate(d,row):
    n,n0,a,b,c,*f=row
    tag=f'{a}_{b}_{c}'
    pts=set()
    for ext in ('pts','more'):
        for line in (d/f'{tag}.{ext}').read_text().splitlines():
            x,y,z=map(int,re.findall(r'-?\d+',line.split('#')[0]))
            for Y in ([y] if ext=='pts' else [y,-y]):
                assert (x,Y,z) not in pts
                assert math.gcd(x,z)==1 and (z>0 or z==0 and x==1)
                assert Y**2==sum(v*x**i*z**(6-i) for i,v in enumerate(f))
                pts.add((x,Y,z))
        assert len(pts)==(n0 if ext=='pts' else n)
    form='runs/'+d.name+'/form'
    raw=subprocess.run(['src/linesearch',form,'1','-exact',str(a),str(b),str(c)],capture_output=True,check=True,text=True)
    b1,b2=[literal_eval(t) for t in re.findall(r'\([^()]*\)',raw.stderr)[:2]]
    cmd=('f=Polrev('+str(list(map(int,raw.stdout.split())))+');s=core(content(f),1)[2];'
         'v=hyperellred(f/s^2,&m);print([s,m[1],m[2][1,1],m[2][1,2],m[2][2,1],m[2][2,2]]);print(v[2])\n')
    lines=subprocess.run(['gp','-q'],input=cmd,capture_output=True,check=True,text=True).stdout.splitlines()
    s,h,r,t,u,v=literal_eval(lines[0])
    assert lines[1]=='0' and h==1
    U=[r*i+u*j for i,j in zip(b1,b2)]
    V=[t*i+v*j for i,j in zip(b1,b2)]
    X=sorted({(x,z) for x,y,z in pts})
    assert all((x,-y,z) in pts for x,y,z in pts)
    return dict(model=d.name,method=d.parent.name,line=[a,b,c],f=f,U=U,V=V,s=s,
                small=n0,count=n,x=X)

def check_stage(d):
    lines={tuple(r[:3]) for r in rows(d/'scores')}
    restricted={tuple(r[:3]) for r in rows(d/'raw')}
    assert lines==restricted
    first=rows(d/'first')
    assert all(tuple(r[1:4]) in lines for r in first)
    assert len(first)==int((d/'reduced').read_text().splitlines()[-1].split()[1])
    second=rows(d/'second')
    third=rows(d/'third')
    closed=rows(d/'closed')
    for records,limit,new in [(first,220,second),(second,315,third),(third,410,closed)]:
        expected=sorted(r[1:] for r in records if r[0]>=limit)
        assert expected==sorted(r[2:] if new is closed else r[1:] for r in new)
    for r in closed: assert r[1:] in third
    return [len(lines),len(first),len(second),len(third),len(closed),max((r[0] for r in closed),default=0)],closed

def export(names):
    sections=[]
    models=[]
    for name in sorted(names):
        d=Path('runs')/name
        r=(d/'result').read_text().split()
        assert name==r[0]
        meta=list(map(int,r[1:7]))
        assert int((d/'surface.log').read_text().split('sieve survivors, ')[1].split()[0])==meta[0]
        assert len(rows(d/'crossings'))==meta[1]
        pair=next(l for l in Path(f'models/out/model_{name}_red.gp').read_text().splitlines() if l.startswith('PAIR ='))
        model=dict(name=name,pair=literal_eval(pair.split(' = ')[1][:-1]),form=rows(d/'form')[0],nodes=rows(d/'nodes'),
                   conics=len(rows(d/'conics')),incidence=meta)
        for directory in ['runs','extra']:
            if directory=='extra' and int(name[1:])>256: continue
            e=Path(directory)/name
            stats,closed=check_stage(e)
            if directory=='extra':
                assert not {tuple(r[:3]) for r in rows(d/'scores')}.intersection(tuple(r[:3]) for r in rows(e/'scores'))
            model[directory]=stats
            for row in closed: sections.append(certificate(e,row))
        models.append(model)
    sections.sort(key=lambda c:(-c['count'],c['model'],c['line']))
    write('models.jsonl',models)
    write('sections.jsonl',sections)
    for method in ('runs','extra'):
        sel=[m[method] for m in models if method in m]
        print(method,len(sel),list(map(sum,zip(*sel)))[:5],max(a[-1] for a in sel))
    print('Incidences',list(map(sum,zip(*(m['incidence'] for m in models))))[:5])
    print('Conics',sum(m['conics'] for m in models))
    print('Leaders',[(r['model'],r['line'],r['count']) for r in sections[:5]])
    return sections

if __name__=='__main__':
    names=[f'm{n:04d}' for n in range(1,257)]+[f'm{l[0]:04d}' for l in rows(Path('split.txt'))]
    assert len(set(names))==len(names)==1024
    if '--partial' in sys.argv:
        names=[m for m in names if (Path('runs')/m/'result').is_file() and (int(m[1:])>256 or (Path('extra')/m/'result').is_file())]
    export(names)

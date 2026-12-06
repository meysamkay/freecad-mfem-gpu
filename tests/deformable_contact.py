"""Two-body contact: action/reaction, compliance, opening, slip and tangent."""
import copy
import json
import math
from pathlib import Path
import subprocess
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'examples'))
sys.path.insert(0,str(ROOT/'addon'))
from generate import block
from mfem_freecad.contact_mesh import stencils
OUT=ROOT/'results/deformable-tests'; OUT.mkdir(exist_ok=True)
exe=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'build-cpu/mfem-solid').resolve()
devices=sys.argv[2:] or ['cpu']

def problem(n=2, m=2, travel=-0.03):
    a=block(n,mode='none'); b=block(m,mode='none')
    for p in b['nodes']: p[2]-=1.01
    count=len(a['nodes'])
    a['nodes']+=b['nodes']; a['elements'] += [[n+count for n in t] for t in b['elements']]
    for i,p in enumerate(a['nodes']):
        for c in (0,1):
            if abs(p[c])<1e-10: a['dirichlet'].append(dict(node=i,component=c,value=0.0))
        if abs(p[2]-1)<1e-10: a['dirichlet'].append(dict(node=i,component=2,value=travel))
        if abs(p[2]+1.01)<1e-10: a['dirichlet'].append(dict(node=i,component=2,value=0.0))
    slave={i for i,p in enumerate(a['nodes']) if abs(p[2])<1e-10}
    master={i for i,p in enumerate(a['nodes']) if abs(p[2]+0.01)<1e-10}
    a['contact']=dict(type='deformable_small_sliding',penalty=100000.,pairs=stencils(a['nodes'],a['elements'],slave,master,[0,0,1]))
    a['solver']=dict(steps=10,verify_tangent=True)
    return a,count

def run(j,name,device,success=True):
    j=copy.deepcopy(j);j['device']=device
    path=OUT/(name+'-'+device)
    path.with_suffix('.job.json').write_text(json.dumps(j))
    p=subprocess.run([str(exe),str(path.with_suffix('.job.json')),str(path.with_suffix('.json'))],capture_output=True,text=True,timeout=120)
    path.with_suffix('.log').write_text(p.stdout+p.stderr)
    r=json.loads(path.with_suffix('.json').read_text())
    assert (p.returncode==0)==success,(name,r)
    return r

report={}
for device in devices:
    j,count=problem()
    r=run(j,'compression',device)
    cf=r['contact_force_N'][2]
    assert cf>0 and abs(cf+r['contact_master_force_N'][2])<1e-10
    assert max(abs(v) for v in r['support_reaction_N'])<1e-6
    assert r['tangent_relative_error']<1e-6, r['tangent_relative_error']
    upper=[u[2] for p,u in zip(j['nodes'][:count],r['displacement'][:count]) if abs(p[2])<1e-9]
    lower=[u[2] for p,u in zip(j['nodes'][count:],r['displacement'][count:]) if abs(p[2]+.01)<1e-9]
    assert -0.015<sum(lower)/len(lower)<-0.005,lower
    assert abs((-0.03-sum(upper)/len(upper))-sum(lower)/len(lower))<1e-6
    # Independent uniaxial neo-Hookean solution, solved by bisection.
    mu=1000/2.6; lam=1000*.3/(1.3*.4)
    def pressure(stretch):
        lo,hi=.9,1.1
        for _ in range(80):
            t=(lo+hi)/2
            if mu*(t*t-1)+lam*math.log(stretch*t*t)>0: hi=t
            else: lo=t
        return -(mu*stretch+(lam*math.log(stretch*t*t)-mu)/stretch)
    lo,hi=0,.02
    for _ in range(80):
        compression=(lo+hi)/2
        if 2*compression+pressure(1-compression)/100000 > .02: hi=compression
        else: lo=compression
    expected=pressure(1-compression)
    assert abs(cf-expected)/expected<1e-7,(cf,expected)
    opened,_=problem(travel=.01)
    ro=run(opened,'opening',device)
    assert max(abs(x) for x in ro['contact_force_N'])<1e-9
    nonmatching,_=problem(4,2)
    rn=run(nonmatching,'nonmatching',device)
    assert abs(rn['contact_force_N'][2]-cf)/cf<1e-6
    # Common rigid translation must preserve gaps, forces and the solution.
    translated=copy.deepcopy(j)
    for p in translated['nodes']:
        for c,v in enumerate((2.,-3.,4.)):p[c]+=v
    rt=run(translated,'translation',device)
    assert abs(rt['contact_force_N'][2]-cf)<1e-6
    # Small tangential translation is free: no friction or artificial shear.
    sliding=copy.deepcopy(j)
    for bc in sliding['dirichlet']:
        if bc['node']<count and bc['component']==0:bc['value']=.001
    rtiny=run(sliding,'frictionless-slip',device)
    assert abs(rtiny['contact_force_N'][2]-cf)<1e-6
    assert abs(rtiny['support_reaction_N'][0])<1e-6
    # A rotated reference geometry must give the same physical response.
    rotated=copy.deepcopy(j)
    rotated['nodes']=[[p[2],p[1],-p[0]] for p in j['nodes']]
    for bc in rotated['dirichlet']:
        if bc['component']==0:bc['component']=2;bc['value']*=-1
        elif bc['component']==2:bc['component']=0
    for pair in rotated['contact']['pairs']:pair['normal']=[1,0,0]
    rr=run(rotated,'rotated-reference',device)
    assert abs(rr['contact_force_N'][0]-cf)<1e-6
    # Malformed weights and self-contact must fail before solving.
    invalid=copy.deepcopy(j);invalid['contact']['pairs'][0]['weights']=[.5,.5,.5]
    assert 'normalized' in run(invalid,'bad-weights',device,False)['error']
    invalid=copy.deepcopy(j);invalid['contact']['pairs'][0]['master']=[0,1,2]
    assert 'disconnected' in run(invalid,'self-contact',device,False)['error']
    # Sufficient tangential travel triggers the explicit model-validity guard.
    slipping,_=problem(travel=-.03)
    for b in slipping['dirichlet']:
        if b['node']<count and b['component']==0:b['value']=.2
    rs=run(slipping,'excessive-slip',device,False)
    assert 'sliding' in rs['error'],rs
    report[device]=dict(force_N=cf,analytic_force_N=expected,tangent_error=r['tangent_relative_error'],
                        nonmatching_force_N=rn['contact_force_N'][2],opening_force_N=ro['contact_force_N'],
                        lower_interface_displacement_mm=sum(lower)/len(lower))
if len(devices)>1:
    assert abs(report[devices[0]]['force_N']-report[devices[1]]['force_N'])<1e-7
(OUT/'report.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))

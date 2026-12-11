"""Exact rational cross-check of the HTML calculator. Python 3 and Node.js required."""
from pathlib import Path
from fractions import Fraction as F
import math, shutil, sys
import subprocess,json
import random
html=Path(__file__).resolve().parents[1]/"tool"/"weighted-simes.html"
random.seed(149)
def conservative(n,m,B,q,e):
    H=sum(F(1,k) for k in range(1,m+1))
    x=m*B/(n+1)
    if B==1 or m==1:H=F(1)
    if x<=F(1,2) and (m<=81 or 82*q+21*x<60):
        R=F(0)
        for h in range(min(80,m-1)):
            vals=[]
            for d in [0,h,h//2,h//4]:
                vals.append(((h+2)*q+(d+1)*x)**d*math.factorial(h-d)/math.factorial(h))
            R+=min(vals)*F(h+1,h+2)
        if m>=82:
            r=(q+x/4+(2*q+x)/80)/F(3,4)
            R+=4*r**20/(1-r)
        H=min(H,1+(m-1)*(B-1)*R/(n+1))
    return q*(1-e)/(1+e)/H

cases=[(19999,100,2,'0.05','0'),(19999,100,2,'0.05','0.01'),(1,1,3,'0.05','0'),(1,101,1,'0.05','0'),(327,82,2,'0.25','0'),(323,81,2,'0.25','0'),(327,82,2,'0.26','0'),(323,81,2,'0.60','0'),(100000,500,2,'0.5','0'),(100000,500,2,'0.7','0')]
for _ in range(60):
    m=random.choice([1,2,7,58,81,82,93,127,300])
    B=random.choice([1,1.1,2,5])
    cases.append((random.choice([32,1299,50000,120000]),m,B,random.choice(['0.05','0.01','0.25','0.51','0.002']),random.choice(['0','0.05'])))
sets=[[F(random.randrange(100),2000) for i in range(min(m,80))] for n,m,b,q,e in cases]
rows=[list(map(str,z))+[','.join(str(float(x)) for x in J)] for z,J in zip(cases,sets)]
src=html.read_text()
code="""let fields={};for(let id of ['n','m','alpha','B','eps','values','subset','level','msg','detail','reset'])fields[id]={value:'',textContent:''};
const document={getElementById:id=>fields[id],addEventListener:()=>{}};
""" + src.split('<script>')[1].split('</script>')[0] + """
$('reset').onclick();console.log($('level').textContent);console.log($('msg').textContent)
for(let r of """+json.dumps(rows)+"""){
 ['n','m','B','alpha','eps','values'].forEach((k,i)=>$(k).value=r[i]);update();
 console.log(JSON.stringify([$('level').textContent,$('subset').textContent]))}
 $('alpha').value='1';update();if($('level').textContent!=='')throw Error('Invalid input');
 $('reset').onclick();$('values').value='0.001 0.002 1.2';update();
 if(!$('subset').textContent.includes('exceeds'))throw Error('Missing warning');
"""
results=subprocess.run(['node','-'],input=code,text=True,capture_output=True,check=True).stdout.splitlines()
print('Default',results[0],results[1])
assert len(results)==2+len(cases)
for (n,m,b,q,e),subset,line in zip(cases,sets,results[2:]):
    level,answer=json.loads(line)
    level=F(level)
    exact=conservative(n,m,F(str(b)),F(q),F(e))
    assert 0<=exact-level<F(2,10**12),(n,m,b,q,e,float(exact),float(level))
    truth=max([0]+[sum(x<=level*k/m for x in subset)-k+1 for k in range(1,m+1)])
    assert f'at least {truth} true' in answer
print('Passed',len(cases),'rational level and subset checks. Invalid design and invalid p-value rejected.')
print('HTML script executed in Node with stub fields, without browser rendering.')


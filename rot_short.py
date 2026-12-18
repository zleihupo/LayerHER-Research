"""Reuse coincident points by recording their original computation name."""
from rot_symmetric import *
def reuse(new,old):
    a=folder/(new+'.json')
    if a.exists():return
    r=json.loads((folder/(old+'.json')).read_text())
    r.update(name=new,reused_from=old)
    log=(folder/(old+'.txt')).read_text()
    (folder/(new+'.txt')).write_text(log.replace('RESULT '+old+' ','RESULT '+new+' '))
    a.write_text(json.dumps(r,indent=2))
if __name__=='__main__':
    key='C07_2'
    for x,y in [('E','Dyp'),('Eym','D'),('Exp','Dxy'),('Ezp','Dyz'),('Exyn','Dxm'),('Eyzn','Dzm')]:
        reuse(key+'_'+x,key+'_'+y)
    with ThreadPoolExecutor(3) as pool:list(pool.map(job,probes(key,'E')+mixed(key,'E')+reverse(key,'E')))
    print(inspect(key,'E'),np.linalg.eigvalsh(centered(key,'E')))

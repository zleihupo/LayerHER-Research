from neb_model import *
def tests():
    scores=list(csv.DictReader(open(out/'neb_scores.csv')))
    best=min(scores,key=lambda r:float(r['MAE']))['length']
    rows=list(csv.DictReader(open(out/'neb_points.csv')))
    d={}
    for j,s in enumerate(scores):
        for r in rows:
            n=int(r['image'])
            if r['length']!=s['length'] or not 0<n<10:continue
            if s['length']!=best and n!=int(s['peak_index']):continue
            d[f'check3B{j}_{n}']=task(np.array([float(r[f]) for f in fields]),int(n>5))
    return d
if __name__=='__main__':dispatch(tests())

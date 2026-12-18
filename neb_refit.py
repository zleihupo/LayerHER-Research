from neb_probe import *
def check():
    records=[audit(k,*a) for k,a in (anchors()|tests()).items()]
    save('neb_audit.csv',records)
    rows=list(csv.DictReader(open(out/'neb_points.csv')))
    p=[]
    for k in tests():
        j,n=map(int,k[7:].split('_'))
        r=rows[11*j+n]
        assert int(r['image'])==n
        actual=E(k)-E(ends[0])
        p.append(dict(name=k,image=n,length=r['length'],pred_eV=r['delta_eV'],actual_eV=actual,error_eV=float(r['delta_eV'])-actual))
    save('neb_compare.csv',p)
if __name__=='__main__':
    check()
    fit(anchors()|tests(),'neb2')

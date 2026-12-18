from soft_line import *
def scan():
    rows=[]
    for name,v in (tests()|line()).items():
        audit(name,v)
        r=(1 if name[4]=='p' else -1)*int(name[5:])*.01
        rows.append(dict(key=name,offset_A=r,delta_meV=(energy(name)-energy(q))*1000))
    rows.append(dict(key=q,offset_A=0,delta_meV=0))
    rows.sort(key=lambda x:x['offset_A'])
    save('soft_line.csv',rows)
    return rows
if __name__=='__main__':print(scan())

import glob
cls=[int(l) for l in open('red_p5.txt.classof')]
done=set(); sols=0; bad=0
for fn in glob.glob('all/r_*.txt'):
    for l in open(fn):
        t=l.split()
        if not t or t[0]=='DONE': continue
        if t[1]=='INVALID': bad+=1; continue
        done.add(int(t[0])); sols+=int(t[5])
hit={}
for n in done: hit[cls[n]]=hit.get(cls[n],0)+1
print('rows done',len(done),'solutions',sols,'invalid',bad,'classes hit',len(hit),'of',len(set(cls)))
print('min rows per hit class',min(hit.values()))

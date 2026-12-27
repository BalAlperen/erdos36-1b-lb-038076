"""tree data (npz) -> one flat little-endian file for the Rust checker. usage: export.py dir out.bin"""
import numpy as np,glob,sys,struct
R=[]
for f in sorted(glob.glob(sys.argv[1]+'/*.npz')):
    z=np.load(f)
    for k,t in (('imp',0),('leaf',1),('spl',2),('big',3)):
        if k+'_id' in z.files:
            c={x:z[k+'_'+x] for x in {'imp':('id','y','ct','B1'),'leaf':('id','y','ct'),'spl':('id','j','a','b','cut'),'big':('id','l','u','B')}[k]}
            for i in range(len(c['id'])): R.append((int(c['id'][i]),t,len(R),c,i))
R.sort(key=lambda r:(r[0],r[1],r[2]));F=lambda a:np.ascontiguousarray(a,dtype='<f8').tobytes()
with open(sys.argv[2],'wb') as o:
    o.write(struct.pack('<QQ',len(R),60))
    for id_,t,_,c,i in R:
        o.write(struct.pack('<QQ',id_,t))
        if t==2: o.write(struct.pack('<QQQd',int(c['j'][i]),int(c['a'][i]),int(c['b'][i]),float(c['cut'][i])));continue
        if t==3: o.write(F(c['l'][i])+F(c['u'][i])+F(c['B'][i]));continue
        assert c['y'].shape[1] in (447,448) and c['ct'].shape[1]==60
        o.write(F(c['y'][i][:447])+np.ascontiguousarray(c['ct'][i],dtype='<u8').tobytes()+(F(c['B1'][i]) if t==0 else b''))
print(len(R),'records')

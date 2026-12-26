import ctypes as C,base64,json,sys,hashlib,math
h=C.CDLL('libhdf5_serial.so.310');l=C.CDLL('libhdf5_serial_hl.so.310');I=C.c_longlong;P=C.c_char_p
def sig(lib,n,args,rest):
 f=getattr(lib,n);f.argtypes=args;f.restype=rest
sig(l,'H5LTopen_file_image',[C.c_void_p,C.c_size_t,C.c_uint],I)
sig(h,'H5Dopen2',[I,P,I],I);sig(h,'H5Dget_space',[I],I);sig(h,'H5Sget_simple_extent_ndims',[I],C.c_int)
sig(h,'H5Sget_simple_extent_dims',[I,C.c_void_p,C.c_void_p],C.c_int)
sig(h,'H5Dget_type',[I],I);sig(h,'H5Tget_class',[I],C.c_int);sig(h,'H5Tget_size',[I],C.c_size_t)
sig(h,'H5Dread',[I,I,I,I,I,C.c_void_p],C.c_int)
for n in ['H5Dclose','H5Sclose','H5Tclose','H5Fclose']:sig(h,n,[I],C.c_int)
assert h.H5open()>=0
native=I.in_dll(h,'H5T_NATIVE_DOUBLE_g').value
def read(f,p):
 d=h.H5Dopen2(f,p.encode(),0);assert d>=0,p
 s=h.H5Dget_space(d);n=h.H5Sget_simple_extent_ndims(s);assert n>=0
 dims=(C.c_ulonglong*max(1,n))();assert h.H5Sget_simple_extent_dims(s,dims,None)==n
 shape=list(dims[:n]);t=h.H5Dget_type(d);assert h.H5Tget_class(t)==1 and h.H5Tget_size(t)==8
 buf=(C.c_double*math.prod(shape))();assert h.H5Dread(d,native,0,0,0,buf)>=0
 for fun,k in [('H5Tclose',t),('H5Sclose',s),('H5Dclose',d)]:assert getattr(h,fun)(k)>=0
 return [list(buf),shape]
def parse(b,keys,norb,nb):
 mem=C.create_string_buffer(b);f=l.H5LTopen_file_image(mem,len(b),0);assert f>=0
 out={}
 for k in keys:
  z=read(f,'/e0/hloc/'+k);assert z[1]==[norb,norb,2]
  rows=[]
  for i in range(norb):
   for j in range(nb):
    p=f'/bath/bath/{k}/{i}/{j}';ep=read(f,p+'/eps');vv=read(f,p+'/V');assert ep[1]==[] and vv[1]==[norb,2]
    rows.append([ep,vv])
  out[k]=[z,rows]
 assert h.H5Fclose(f)>=0
 return out
while True:
 line=sys.stdin.readline().strip()
 if not line or line=='DONE':break
 name,keys,norb,nb=json.loads(line)
 parts=[]
 while True:
  p=sys.stdin.readline().strip()
  if p=='END':break
  if not p:raise EOFError
  parts.append(p)
 b=base64.b64decode(''.join(parts))
 print('RESULT '+json.dumps([name,hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest(),parse(b,keys,norb,nb)]),flush=True)

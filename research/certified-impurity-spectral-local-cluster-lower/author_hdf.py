import sys,ctypes as C,base64,json,hashlib,math
h=C.CDLL("libhdf5_serial.so.310");l=C.CDLL("libhdf5_serial_hl.so.310");I=C.c_longlong;P=C.c_char_p
l.H5LTopen_file_image.argtypes=[C.c_void_p,C.c_size_t,C.c_uint];l.H5LTopen_file_image.restype=I
h.H5Lget_name_by_idx.argtypes=[I,P,C.c_int,C.c_int,C.c_ulonglong,C.c_void_p,C.c_size_t,I];h.H5Lget_name_by_idx.restype=C.c_ssize_t
l.H5LTget_dataset_info.argtypes=[I,P,C.c_void_p,C.c_void_p,C.c_void_p];l.H5LTget_dataset_ndims.argtypes=[I,P,C.c_void_p];l.H5LTread_dataset_double.argtypes=[I,P,C.c_void_p]
h.H5Fclose.argtypes=[I]
def keys(f,p):
 out=[]
 for i in range(10000):
  b=C.create_string_buffer(1024);n=h.H5Lget_name_by_idx(f,p.encode(),0,0,i,b,1024,0)
  if n<0:break
  out.append(b.value.decode())
 return out
def read(f,p):
 p=p.encode();n=C.c_int();assert l.H5LTget_dataset_ndims(f,p,C.byref(n))>=0
 d=(C.c_ulonglong*max(n.value,1))();t=C.c_int();size=C.c_size_t();assert l.H5LTget_dataset_info(f,p,d,C.byref(t),C.byref(size))>=0
 assert t.value==1 and size.value==8,(p,t.value,size.value)
 z=(C.c_double*math.prod(d[:n.value]))();assert l.H5LTread_dataset_double(f,p,z)>=0
 return list(z),list(d[:n.value])
def parse(b):
 mem=C.create_string_buffer(b);f=l.H5LTopen_file_image(mem,len(b),0);assert f>=0
 result={}
 for k in keys(f,"/e0/hloc"):
  e=read(f,"/e0/hloc/"+k);p="/bath/bath/"+k;r=[]
  for j in sorted(keys(f,p),key=int):
   for a in sorted(keys(f,p+"/"+j),key=int):
    r.append([read(f,p+"/"+j+"/"+a+"/eps"),read(f,p+"/"+j+"/"+a+"/V")])
  result[k]=[e,r]
 h.H5Fclose(f)
 return result
h.H5Eset_auto2(0,None,None)
while True:
 name=sys.stdin.readline().strip()
 if name=="DONE" or not name:break
 chunks=[]
 for line in sys.stdin:
  if line.strip()=="END":break
  chunks.append(line.strip())
 b=base64.b64decode("".join(chunks));result=parse(b)
 print(name,hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest(),json.dumps(result),flush=True)

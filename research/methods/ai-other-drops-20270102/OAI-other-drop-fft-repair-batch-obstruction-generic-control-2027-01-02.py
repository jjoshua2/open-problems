from math import isqrt
for m in range(2,1000):
 r=(2*m-1).bit_length();N=2*m*r;B=isqrt(N)+(isqrt(N)**2<N);u=m//2-B;v=(m+1)//2+B;D=v-u
 if D<m:
  print('first binary m upper-bound window degree strictly below m',m,'r',r,'window degree',D,'full shift batch at least',2**m)
  break
for m in (8,16,32,64):
 r=(2*m-1).bit_length();N=2*m*r;B=isqrt(N)+(isqrt(N)**2<N);D=2*B+(m%2);print(m,D,2**m)

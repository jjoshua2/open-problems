function screen(){
let k=Array(12).fill(-1),count=0,miss=0,min=1e9,arg=null,first=null,bins=Array(6).fill(0),fails=Array(6).fill(0);
function sturm(x){let c=0,d=1;for(let j=0;j<12;j++){let diag=k[j]<0?-.75:-(2*k[j]+1)/8;d=diag-x-1/d*(j?1:0);if(Math.abs(d)<1e-12)d=-1e-12;if(d<0)c++}return c}
function eig(i){let l=-6,h=2;for(let b=0;b<20;b++){let m=(l+h)/2;if(sturm(m)>=i)h=m;else l=m}return l}
function rec(i,lo,high,c){if(lo>32)return;if(i===12){count++;bins[high]++;let e=eig(1)+eig(2)+c;if(e<min){min=e;arg=k.slice()}if(e< -5.315){miss++;fails[high]++;if(first===null)first={k:k.slice(),e}}return}k[i]=-1;rec(i+1,lo,high,c);for(let j=6;j<16;j++){k[i]=j;rec(i+1,lo+j,high+1,c+j*(j+1)/128)}}
rec(0,0,0,0);return{count,bins,min,arg,miss,fails,first}}

console.log(JSON.stringify(screen(),null,2));

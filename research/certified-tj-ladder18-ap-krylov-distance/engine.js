function engine(n=9){
if(n!==9)throw Error('n');const pc=x=>{let k=0;while(x){x&=x-1;k++}return k},edges=[];for(let x=0;x<3;x++)for(let y=0;y<3;y++){let i=3*x+y;if(x<2)edges.push([i,i+3]);if(y<2)edges.push([i,i+1])}let seams=[];for(let y=0;y<3;y++)seams.push([6+y,y,1],[y,6+y,-1]);
let st=Array.from({length:100},()=>[]),si=new Int32Array(1<<18).fill(-1),sc=new Int16Array(1<<18).fill(-1);
for(let n=0;n<3**9;n++){let x=n,a=0,b=0,m=0;for(let i=0;i<9;i++){let z=x%3;x=Math.floor(x/3);if(z===1)a++;if(z===2)b++;m|=z<<(2*i)}if(a>8||b>8||a+b<7||a+b>9)continue;let k=10*a+b;st[k].push(m)}
for(let k=0;k<100;k++){st[k].sort((a,b)=>a-b);for(let i=0;i<st[k].length;i++){si[st[k][i]]=i;sc[st[k][i]]=k}}
let blocks=[],offset=new Int32Array(100).fill(-1),N=0;
for(let k=0;k<100;k++){let a=Math.floor(k/10),b=k%10;if(!st[k].length)continue;let q=10*(8-a)+8-b;if(q<0||q>=100||!st[q].length)continue;offset[k]=N;blocks.push({k,q,offset:N,na:st[k].length,nb:st[q].length});N+=st[k].length*st[q].length}
if(N!==1969110)throw Error('dimension '+N);
const nh=(m,i)=>m>>(2*i)&3;
function car(m,j,create){let b=1<<j;if(Boolean(m&b)===create||create&&(m&(3<<(j&~1))))return null;return[m^b,pc(m&(b-1))%2?-1:1]}
function localH(m){let o=new Map,add=(s,x)=>o.set(s,(o.get(s)||0)+x);for(let [i,j]of edges){let a=nh(m,i),b=nh(m,j);if(a&&b&&a!==b){add(m,-2);add(m^(3<<(2*i))^(3<<(2*j)),2)}else if(!!a!==!!b){let src=a?i:j,dst=a?j:i,s=(a||b)===1?0:1,u=car(m,2*src+s,false),v=car(u[0],2*dst+s,true);add(v[0],-8*u[1]*v[1])}}return [...o].filter(x=>x[1])}
let ht=st.map(a=>a.map(m=>localH(m).map(([n,h])=>[si[n],h])));function op(m,label){let [i,c]=label.split(':');i=Number(i);let s=nh(m,i);if(c==='n')return s?[m,1]:null;if(c==='z')return s?[m,s===1?1:-1]:null;if(c==='p'||c==='m')return s===(c==='p'?2:1)?[m^(3<<(2*i)),1]:null;let spin=Number(c[1]),cre=c[0]==='c',a=car(m,i*2+spin,cre);if(!a)return null;if(c[2]==='L')a[1]*=pc(cre?m:a[0])%2?-1:1;return a}
let all=seams.map(([i,j,t])=>[[i+':z',j+':z',1],[i+':n',j+':n',-1],[i+':p',j+':m',2],[i+':m',j+':p',2],...[0,1].flatMap(s=>[[i+':c'+s+'L',j+':a'+s,-8*t],[i+':a'+s+'L',j+':c'+s,-8*t]])]);
let keys=[...new Set(all.flatMap(t=>t.flatMap(x=>x.slice(0,2))))],OT=new Map;for(let k of keys)OT.set(k,st.map(a=>a.flatMap((m,i)=>{let u=op(m,k);if(!u)return[];return [[i,sc[u[0]],si[u[0]],u[1]]]})));
let Z=()=>new Float64Array(N),sectorIndex=(a,b)=>{let k=sc[a],q=sc[b];if(k<0||q<0||offset[k]<0||q!==88-k)throw Error('sector '+k+','+q);return offset[k]+si[a]*st[q].length+si[b]}
function apply(v,mode='full',edge=-1){if(v.length!==N)throw Error('vector length');let mx=0;for(let i=0;i<N;i++){if(!Number.isSafeInteger(v[i]))throw Error('noninteger');mx=Math.max(mx,Math.abs(v[i]));}if(mx*420>2**53-1)throw Error('row absolute bound');let out=Z();if(mode==='full'||mode==='internal'){for(let B of blocks){let {k,q,offset:o,na,nb}=B,la=ht[k],lb=ht[q];for(let a=0;a<na;a++){let sa=o+a*nb;for(let [aa,h]of la[a]){let ta=o+aa*nb;for(let b=0;b<nb;b++)out[ta+b]+=h*v[sa+b]}for(let b=0;b<nb;b++){let z=v[sa+b];if(!z)continue;for(let [bb,h]of lb[b])out[sa+bb]+=h*z}}}}
 if(mode==='full'||mode==='seam'){let terms=edge<0?all.flat():all[edge];for(let [a,b,h]of terms){let A=OT.get(a),B=OT.get(b);for(let {k,q,offset:o,nb}of blocks){let la=A[k],lb=B[q];if(!la.length||!lb.length)continue;let kk=la[0][1],qq=lb[0][1],oo=offset[kk];if(oo<0||qq!==88-kk)throw Error('operator sector');let nn=st[qq].length;for(let [i,ki,ii,g]of la){let s=o+i*nb,t=oo+ii*nn;if(ki!==kk)throw Error('charge');for(let[j,kj,jj,f]of lb){if(kj!==qq)throw Error('charge');out[t+jj]+=h*g*f*v[s+j]}}}}}
 return out;}
function decode(i){let B=blocks.findLast(x=>x.offset<=i),r=i-B.offset,a=Math.floor(r/B.nb),b=r%B.nb;return[st[B.k][a],st[B.q][b]]}
function column(a,b){let out=new Map,add=(x,y,h)=>{let i=sectorIndex(x,y);out.set(i,(out.get(i)||0)+h)};for(let[x,h]of localH(a))add(x,b,h);for(let[y,h]of localH(b))add(a,y,h);for(let [u,v,h]of all.flat()){let x=op(a,u),y=op(b,v);if(x&&y)add(x[0],y[0],h*x[1]*y[1])}return new Map([...out].filter(([i,h])=>h))}
return {N,edges,seams,blocks,st,si,sc,offset,sectorIndex,apply,decode,column,Z};}
module.exports=engine;

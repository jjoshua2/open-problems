'use strict';
function run(D){
const gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a<0n?-a:a},F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<=0n)throw Error('den');return[a,b]},red=x=>{let g=gcd(...x);return[x[0]/g,x[1]/g]},A=(x,y)=>F(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),M=(x,y)=>F(x[0]*y[0],x[1]*y[1]),S=(x,y)=>A(x,F(-y[0],y[1])),D0=(x,y)=>F(x[0]*y[1],x[1]*y[0]),P=(x,k)=>F(x[0]**BigInt(k),x[1]**BigInt(k)),cmp=(x,y)=>x[0]*y[1]<y[0]*x[1]?-1:x[0]*y[1]>y[0]*x[1]?1:0,one=F(1),zero=F(0),min=(x,y)=>cmp(x,y)<0?x:y;
const ceilF=x=>F((x[0]+x[1]-1n)/x[1]);
const old=D.old.filter(x=>x.C).map(x=>({t:F(...x.T),C:F(...x.C)})),nw=D.newrows.filter(x=>x.C).map(x=>{let[a,b]=[F(...x.A3),F(...x.X)];if(cmp(a,one)>=0||cmp(b,one)>=0)throw Error('bad Teff');return{t:F(...x.T),C:ceilF(F(...x.C))}});
function best(f,T,d){let z=one,t=null;for(let a of f){if(cmp(a.t,T)>0)continue;let v=M(a.C,P(D0(a.t,T),d));if(cmp(v,z)<0){z=v;t=a.t.map(String)}}return {v:z,t}}
function choose(n,k){n=BigInt(n);let v=1n;for(let i=1;i<=k;i++){let j=BigInt(i);v=v*(n-j+1n)/j}return v}
function tail(q,d,k){let [p,b]=q,e=b-p,s=0n;for(let j=0;j<k;j++)s+=choose(d+k-1,k-1-j)*b*p**BigInt(j)*e**BigInt(k-j-1);return F(p**BigInt(d)*s,b**BigInt(d)*e**BigInt(k))}
function expup(x){let a=one,t=one;for(let k=1;k<=32;k++){t=red(D0(M(t,x),F(k)));a=red(A(a,t))}let tail=red(D0(D0(M(t,x),F(33)),S(one,D0(x,F(34)))));return red(A(a,tail))}
function up(x){let[a,b]=x;if(!a)return['0',0];let e=a.toString().length-b.toString().length;function g(e){return e>=0?a>=b*10n**BigInt(e):a*10n**BigInt(-e)>=b}while(!g(e))e--;while(g(e+1))e++;let k=13-e;let u=k>=0?F(a*10n**BigInt(k),b):F(a,b*10n**BigInt(-k));return[((u[0]+u[1]-1n)/u[1]).toString(),-k]}
function localUnit(a,b){let ops=[];for(let k=0;k<2;k++){let x=a>>k&1,y=b>>k&1;ops.push([k,x!==y?x:'project'+x])}return ops}
function apply(s,k,c){if(c==='project0')return s>>k&1?null:[s,1];if(c==='project1')return s>>k&1?[s,1]:null;if((s>>k&1)===c)return null;let m=s&((1<<k)-1),sg=1;while(m){sg=-sg;m&=m-1}return[s^(1<<k),sg]}
const cat=[0,0,0];for(let a=0;a<4;a++)for(let b=0;b<4;b++)for(let c=0;c<4;c++)for(let d=0;d<4;d++){let q=[(a&1)-(b&1),(a>>1)-(b>>1)],r=[(c&1)-(d&1),(c>>1)-(d>>1)];if(q.some((x,i)=>x+r[i]))continue;let n=q.reduce((s,x)=>s+Math.abs(x),0);cat[n]++;let ops=[...localUnit(a,b),...localUnit(c,d).map(([k,x])=>[k+2,x])],nonzero=[];for(let s=0;s<16;s++){let x=s,sg=1;for(let[k,t]of ops.slice().reverse()){let v=apply(x,k,t);if(!v){sg=0;break}x=v[0];sg*=v[1]}if(sg)nonzero.push([s,x,sg])}if(nonzero.length!==1||nonzero[0][0]!==b+4*d||nonzero[0][1]!==a+4*c||Math.abs(nonzero[0][2])!==1)throw Error('matrix unit CAR')}
if(cat.join()!=='16,16,4')throw Error('categories');
const rows=[];
for(let Temp of [6,8,10,12]){
 let T=F(Temp),Q=red(D0(F(5656856,1000000),T));if(cmp(Q,one)>=0)throw Error('Q');
 let E=expup(D0(F(4),T)),p=red(D0(one,M(F(2),M(E,A(one,E))))),single=red(D0(one,A(one,E)));
 let cache=new Map;function charged(d){if(cache.has(d))return cache.get(d);let a=min(one,M(F(256),tail(Q,d,6))),b=min(one,M(F(16),tail(Q,2*d,4)));let z=A(M(F(16),P(a,2)),M(F(4),P(b,2)));let v={a,b,z};cache.set(d,v);return v}
 function directCond(d){return cmp(M(F(6),D0(P(Q,2*d),S(one,Q))),P(single,2))<=0}
 function test(d,f){let c=best(f,T,d).v,z=A(P(c,2),charged(d).z);return {c,z,sep:cmp(z,P(p,4))<=0,elementary:cmp(z,D0(P(p,4),F(16)))<=0,cond:cmp(c,D0(M(F(4),P(single,2)),F(13)))<=0}}
 function find(f,key){if(!f.some(x=>cmp(x.t,T)<0))return null;let lo=0,hi=1;while(!test(hi,f)[key]){hi*=2;if(hi>8192)return null}while(hi-lo>1){let m=(hi+lo)>>1;if(test(m,f)[key])hi=m;else lo=m}if(hi>1&&test(hi-1,f)[key])throw Error('not minimal');return hi}
 let lo=0,hi=1;while(!directCond(hi))hi*=2;while(hi-lo>1){let mid=(hi+lo)>>1;if(directCond(mid))hi=mid;else lo=mid}if(hi>1&&directCond(hi-1))throw Error('direct conditional crossover');const directConditional=hi;
 const combined=[...old,...nw],oldCut={sep:find(old,'sep'),elementary:find(old,'elementary'),cond:find(old,'cond')},newCut={sep:find(combined,'sep'),elementary:find(combined,'elementary'),cond:find(combined,'cond')};
 rows.push({T:Temp,directConditional,pminLowerExact:p.map(String),singleLowerExact:single.map(String),Q:Q.map(String),oldCut,newCut,edgeChecks:Object.fromEntries(Object.entries(newCut).map(([key,d])=>[key,d===null?null:[d,up(test(d,combined).c),up(test(d,combined).z),d>1?test(d-1,combined)[key]:null]])),d100:{charge:up(best(combined,T,100).v),q1:up(charged(100).a),q2:up(charged(100).b),FrobeniusSquared:up(test(100,combined).z)}});
}
return{categories:cat,rows,units:'outward scientific [mantissa, exponent]'}
}
if(typeof module!=='undefined'&&require.main===module)console.log(JSON.stringify(run(JSON.parse(require('fs').readFileSync(0,'utf8')))));

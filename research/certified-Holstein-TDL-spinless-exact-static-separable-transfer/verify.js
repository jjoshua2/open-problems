function run(){
const S=10n**30n,N=4096n,as=[S/4n,9n*S/4n,4n*S];
const fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b);
function rt(n){if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}}
const add=([l,u],[v,w])=>[l+v,u+w],neg=([l,u])=>[-u,-l],sub=(a,b)=>add(a,neg(b));
function times([l,u],[v,w]){let q=[l*v,l*w,u*v,u*w];return[fl(q.reduce((a,b)=>a<b?a:b),S),ce(q.reduce((a,b)=>a>b?a:b),S)]}
const rat=(p,q)=>[fl(p*S,q),ce(p*S,q)],div=([l,u],q)=>[fl(l,q),ce(u,q)],integer=(n)=>[n*S,n*S],scale=(a,n)=>times(a,integer(n));
const sqrti=([l,u])=>{if(l<0n)throw Error("sqrt");let x=rt(l*S),y=rt(u*S);return[x,y*y===u*S?y:y+1n]},inv=([l,u])=>{if(l<=0n)throw Error("inverse");return[fl(S*S,u),ce(S*S,l)]};
function atan(q){let sum=[0n,0n];let p=q;for(let i=0;i<60;i++){let t=rat(1n,BigInt(2*i+1)*p);sum=add(sum,i%2?neg(t):t);p*=q*q}let tail=rat(1n,121n*p);return[sum[0],sum[1]+tail[1]]}
const pi=sub(scale(atan(5n),16n),scale(atan(239n),4n)),pi2=times(pi,pi);
function cos(x){let term=integer(1n),sum=term,x2=times(x,x);for(let k=1;k<24;k++){term=div(times(term,x2),BigInt(2*k*(2*k-1)));sum=add(sum,k%2?neg(term):term)}term=div(times(term,x2),48n*47n);return[sum[0],sum[1]+term[1]]}
const u=[];for(let i=0n;i<N;i++){let z=2n*i+1n,sgn=1n;if(z>N){z=2n*N-z;sgn=-1n}u.push(add(integer(2n),scale(cos(div(scale(pi,z),2n*N)),2n*sgn)))} 
function evalY(a,y){if(y<=0n)throw Error("positive");let E=[0n,0n],G=[0n,0n];for(let q of u){let root=sqrti(add(q,[y,y]));E=add(E,root);G=add(G,inv(root))}E=div(E,N);G=div(G,N);let R=sqrti([y,y]),R4=sqrti([y+4n*S,y+4n*S]),IR=inv(R),IY=inv([y,y]),IR4=inv(R4);
let monoE=ce(R4[1]-R[0],2n*N),monoG=ce(IR[1]-IR4[0],2n*N);
let e2=times(pi2,times(IR,add(integer(1n),IY)))[1],g2=times(pi2,times(times(IR,IY),add(integer(1n),scale(IY,3n))))[1];
let remE=ce(e2,24n*N*N),remG=ce(g2,24n*N*N);if(monoE<remE)remE=monoE;if(monoG<remG)remG=monoG;
E=[E[0]-remE,E[1]+remE];G=[G[0]-remG,G[1]+remG];
let F=sub(add(div(neg([a,a]),4n),div(times([y,y],inv([a,a])),4n)),div(E,2n)),d=sub(div(inv([a,a]),4n),div(G,4n));
return {y,E,G,F,d,remainders:[remE,remG]}}
function f0(a){return sub(div(neg([a,a]),4n),scale(inv(pi),2n))}
let rows=[];
for(let idx=0;idx<3;idx++){let a=as[idx],y0=S/1000000n,first=evalY(a,y0),hi=times([a,a],[a,a])[1],last=evalY(a,hi),lo=0n,chosen=first,history=[first,last];if(last.d[0]<=0n)throw Error('upper sign');
if(idx===0){if(first.d[0]<=0n)throw Error('weak sign');hi=y0;}else{if(first.d[1]>=0n)throw Error('strong initial');lo=y0;for(let i=0;i<24;i++){let m=(lo+hi)/2n,e=evalY(a,m);history.push(e);chosen=e;if(e.d[1]<0n)lo=m;else if(e.d[0]>0n)hi=m;else break;}}
let dl=times(chosen.d,[lo-chosen.y,hi-chosen.y])[0],low=chosen.F[0]+(dl<0n?dl:0n),upper=chosen.F[1];if(idx===0){let f=f0(a),l0=f[0]-ce(sqrti([y0,y0])[1],2n);if(l0>low)low=l0;if(f[1]<upper)upper=f[1]}
const ticks=[fl(low,10n**18n),ce(upper,10n**18n)];rows.push({g:[".5","1.5","2"][idx],a,rootBracket:[lo,hi],chosen,history,energy:[low,upper],energyTicks12:ticks,free:f0(a),localized:neg(div([a,a],2n)),priorFloor:["-.711391618670667","-97/72","-17/8"][idx],physicalU:["-.7174376099","-1.390043092","-2.140975128"][idx]})}
return JSON.parse(JSON.stringify({pi,N,scale:S,rows},(_,v)=>typeof v==="bigint"?String(v):v));
}
console.log(JSON.stringify(run(),null,2));

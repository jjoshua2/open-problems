function check(){
const bin=(n,k)=>{if(k<0||k>n)return 0n;let z=1n;for(let a=1;a<=k;a++)z=z*BigInt(n-a+1)/BigInt(a);return z},gcd=(a,b)=>b?gcd(b,a%b):a,pop=x=>{let n=0;while(x){x&=x-1n;n++}return n},occ=(x,L)=>Array.from({length:L},(_,i)=>i).filter(i=>x&(1n<<BigInt(i))),mask=a=>a.reduce((m,i)=>m|1n<<BigInt(i),0n),sign=n=>n%2?-1:1;
function ladder(x,i,create){let b=1n<<BigInt(i);if(Boolean(x&b)===create)return null;return{x:x^b,s:sign(pop(x&(b-1n)))}}
function hop(x,i,j,bc,L){let a=ladder(x,i,false);if(!a)return null;let c=ladder(a.x,j,true);if(!c)return null;return{x:c.x,s:-a.s*c.s*((i===0&&j===L-1||j===0&&i===L-1)?bc:1)}}
function perm(x,L,f,wrap=1){let a=occ(x,L),r=a.map(f),s=sign(r.flatMap((z,i)=>r.slice(i+1).map(v=>v<z?1:0)).reduce((a,b)=>a+b,0));return{x:mask(r),s:s*(x&(1n<<BigInt(L-1))?wrap:1)}}
let T=(x,L,bc)=>perm(x,L,i=>(i+1)%L,bc),Rb=(x,L)=>perm(x,L,i=>L-1-i),Rs=(x,L)=>perm(x,L,i=>(L-i)%L),C=(x,L)=>({x:((1n<<BigInt(L))-1n)^x,s:1}),compose=(f,g,x)=>{let a=g(x),b=f(a.x);return {x:b.x,s:a.s*b.s}},same=(a,b,s=1)=>a.x===b.x&&a.s===s*b.s,Cnum=(x,L)=>occ(x,L).filter(i=>x&(1n<<BigInt((i+1)%L))).length;
let controls=[];for(let L of [4,6,8,10]){let N=L/2,full=(1n<<BigInt(L))-1n,half=0,car=0,TCT=0,ref=0,inter=0,links=0,pf={P:0,A:0},Pphase=sign(N-1);
for(let x=0n;x<=full;x++){let a=occ(x,L),sg=sign(a.reduce((s,i)=>s+i,0)),y=full;for(let i of a.slice().reverse()){let k=ladder(y,i,false);sg*=k.s;y=k.x}if(y!==C(x,L).x||sg!==1)throw "vacuum phase";
for(let j=0;j<L;j++){let q=ladder(C(x,L).x,j,true),r=ladder(x,j,false);if(Boolean(q)!==Boolean(r))throw "PH null";if(q&&!same(C(q.x,L),{x:r.x,s:1}))throw "PH mask";if(q&&q.s!==sign(j)*r.s)throw "PH CAR";car++}
if(a.length!==N)continue;half++;if(Cnum(C(x,L).x,L)!==Cnum(x,L))throw "half C";inter++;
for(let bc of [1,-1]){let t=y=>T(y,L,bc),c=y=>C(y,L),tc=compose(t,c,x),ct=compose(c,t,x);if(!same(tc,ct,bc*Pphase))throw "TC phase";TCT++;let y=x,s=1;for(let j=0;j<L;j++){let a=t(y);y=a.x;s*=a.s}if(y!==x||s!==bc**N)throw "T^L";
for(let i=0;i<L;i++)for(let j of [(i+1)%L,(i+L-1)%L]){let h=hop(x,i,j,bc,L);if(!h)continue;links++;if(h.s>0)pf[bc===1?"P":"A"]++;let cx=C(x,L),ch=hop(cx.x,j,i,bc,L);if(!ch||ch.x!==C(h.x,L).x||ch.s!==h.s)throw "PH H";let tx=t(x),th=t(h.x),hh=hop(tx.x,(i+1)%L,(j+1)%L,bc,L);if(!hh||hh.x!==th.x||tx.s*hh.s!==h.s*th.s)throw "TH";let rx=Rb(x,L),rh=Rb(h.x,L),rr=hop(rx.x,L-1-i,L-1-j,bc,L);if(!rr||rr.x!==rh.x||rx.s*rr.s!==h.s*rh.s)throw "Rb H";if(bc===1){let sx=Rs(x,L),sh=Rs(h.x,L),ss=hop(sx.x,(L-i)%L,(L-j)%L,bc,L);if(!ss||ss.x!==sh.x||sx.s*ss.s!==h.s*sh.s)throw "Rs H"}}}
let r=y=>Rb(y,L),c=y=>C(y,L),s=y=>Rs(y,L);if(!same(compose(r,c,x),compose(c,r,x))||!same(compose(s,c,x),compose(c,s,x),Pphase))throw "reflection PH";ref+=2;
}controls.push({L,N,half,car,TCT,ref,inter,links,positiveHop:pf,P_TC_sign:Pphase,A_TC_sign:-Pphase})}
const L=32,N=16,full=(1n<<32n)-1n;let actual={L,N,dimension:String(bin(L,N)),wrapCARtimesFluxP:-1,wrapCARtimesFluxA:1,wrapHamiltonianP:1,wrapHamiltonianA:-1,occupationClasses:[],translationTrace:[],momentumDims:[],loop:[]};
for(let a of [0,1])for(let b of [0,1]){let count=bin(L-2,N-a-b),tP=sign((N-1)*b),tcP=sign((N-1)*(1-b)),rs=sign((N-a)*(N-a-1)/2),rsc=sign((N-1+a)*(N-2+a)/2);if(tcP!==-tP||rs!==-rsc)throw "actual phase";actual.occupationClasses.push({n0:a,n31:b,count:String(count),Tsign:tP,TCsign:tcP,RsSign:rs,RsCSign:rsc})}
let tr=[];for(let r=0;r<L;r++){let d=gcd(L,r),m=L/d,z=N%m?0n:BigInt(sign((m-1)*(N/m)))*bin(d,N/m);tr.push(z);actual.translationTrace.push({r,d,m,trace:String(z)})}
let dim=[];for(let k=0;k<L;k++){let z=0n;for(let m of [1,2,4,8,16]){let c=m===1?1:k%m===0?m/2:k%(m/2)===0?-m/2:0;z+=BigInt(c*sign((m-1)*(N/m)))*bin(L/m,N/m)}if(z%32n)throw "character";dim.push(z/32n)}if(dim.reduce((s,v)=>s+v,0n)!==bin(L,N)||dim.some((v,i)=>v!==dim[(i+16)%32]||v!==dim[(32-i)%32]))throw "dimension";actual.momentumDims=dim.map(String);
let x=(1n<<16n)-1n,initial=x,edges=[...Array.from({length:16},(_,i)=>[15+i,16+i]),...Array.from({length:15},(_,i)=>[14-i,15-i]),[31,0]],prodP=1,prodA=1;
for(let [i,j]of edges){let p=hop(x,i,j,1,L),a=hop(x,i,j,-1,L);if(!p||!a||p.x!==a.x)throw "cycle";actual.loop.push({from:String(x),to:String(p.x),i,j,P:p.s,A:a.s});prodP*=p.s;prodA*=a.s;x=p.x}if(x!==initial||edges.length!==L||prodP!==-1||prodA!==1)throw "flux loop";actual.loopProduct={P:prodP,A:prodA};
return {actual,controls}}

if(typeof module!=='undefined'&&require.main===module)console.log(JSON.stringify(check(),null,2));

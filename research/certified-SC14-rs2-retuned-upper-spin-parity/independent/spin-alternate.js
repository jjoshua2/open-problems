function spinAlt(M,E){
const R=4,B=9,N=729,scale=10n**18n,T=1000000n,S=10n**12n,k=326932919761n,vl=40965153196n,vu=40965153197n,self=-2556038366482n,a=317591979196n,b=-5825810900000n,F=(x,y)=>x/y-(x<0n&&x%y?1n:0n),C=(x,y)=>-F(-x,y),abs=x=>x<0n?-x:x,dK=K=>a*BigInt(K)+b-E,ck=(x,m)=>{if(!x)throw Error(m)};
const pnorm=p=>p.reduce((x,y)=>x+y*y,0),sum=(p,q)=>p.map((x,i)=>x+q[i]),sub=(p,q)=>p.map((x,i)=>x-q[i]),dist=(u,v)=>pnorm(sub(u.p,v.p)),pack=p=>String.fromCharCode(...p),id=(p,s)=>s*N+(p[0]+4)*81+(p[1]+4)*9+p[2]+4;
let O=[];for(let s=0;s<2;s++)for(let x=-4;x<=4;x++)for(let y=-4;y<=4;y++)for(let z=-4;z<=4;z++){let p=[x,y,z];O.push({p,s,K:pnorm(p),hi:Math.max(...p.map(Math.abs))>1})}
const Kp=M===6?18:17,Kq=Kp+2,highCount=M===6?6:5;
let core=O.map((v,i)=>v.s===0&&v.K<=1?i:-1).filter(i=>i>=0),shell=O.map((v,i)=>v.s===0&&v.K===2?i:-1).filter(i=>i>=0),down0=id([0,0,0],1),ones=O.map((v,i)=>v.s===1&&v.K===1?i:-1).filter(i=>i>=0),map=new Map;
function rec(i,sel){if(sel.length===highCount){for(let z of M===6?[null]:ones){let P=core.concat(sel,[down0],z===null?[]:[z]).sort((x,y)=>x-y),mom=P.reduce((v,i)=>sum(v,O[i].p),[0,0,0]).join(","),r=map.get(mom)||[];r.push(P);map.set(mom,r)}return}for(let j=i;j<=shell.length-highCount+sel.length;j++)rec(j+1,sel.concat(shell[j]))}rec(0,[]);
let dims=[...map.values()].reduce((s,x)=>s+x.length,0),types={},rep=[...map.keys()].filter(k=>k===k.split(",").map(Number).map(Math.abs).sort((x,y)=>y-x).join(","));
for(let [m,r]of map){let t=m.split(",").map(Number).map(Math.abs).sort((x,y)=>y-x).join(",");if(!types[t])types[t]=[0,r.length];ck(types[t][1]===r.length,"type");types[t][0]++}
let cubic=0,sets=new Map([...map].map(([m,r])=>[m,new Set(r.map(pack))]));for(let x=0;x<3;x++)for(let y=0;y<3;y++)if(x!==y){let z=3-x-y;for(let f=0;f<8;f++){let trans=p=>[x,y,z].map((i,j)=>((f>>j&1)?-1:1)*p[i]);for(let [m,r]of map){let key=trans(m.split(",").map(Number)).join(",");for(let P of r){let Q=P.map(i=>id(trans(O[i].p),O[i].s)).sort((a,b)=>a-b);ck(sets.get(key)?.has(pack(Q)),"cubic");cubic++}}}}
let outCache=new Map;
function gcd(x,y){x=Math.abs(x);while(y)[x,y]=[y,x%y];return x}
function outputs(p,q){let ky=p*O.length+q,v=outCache.get(ky);if(v)return v;let P=O[p],Q=O[q],total=sum(P.p,Q.p),out=new Map;for(let u=P.s*N;u<(P.s+1)*N;u++){let V=sub(total,O[u].p);if(V.some(x=>Math.abs(x)>R))continue;let w=id(V,Q.s);if(u>=w||u===p||u===q||w===p||w===q)continue;let d=dist(O[u],P),e=P.s===Q.s?dist(O[w],P):0;ck(d>0&&(!e||e>0),"transfer zero");let num=e?e-d:1,den=e?d*e:d;if(!num)continue;let g=gcd(num,den);out.set(u*O.length+w,{u,w,num:num/g,den:den/g,hi:O[u].hi&&O[w].hi})}outCache.set(ky,out);return out}
function child(ss,u,v,sg){let ch=ss.slice();for(let x of [v,u]){let at=ch.findIndex(z=>z>x);if(at<0)at=ch.length;if(at%2)sg=-sg;ch.splice(at,0,x)}return[pack(ch),sg]}
function tail(dist0){let c=0;while(c*c<4*dist0)c++;let z=0n;for(let m=4n;m<=64n;m++){let K=BigInt(Kp)+2n*m*m-BigInt(c)*m;if(K<BigInt(Kq))K=BigInt(Kq);z+=C(vu*vu*(24n*m*m+2n)*T,m**4n*dK(K))}ck(2n*dK(BigInt(Kp)+2n*65n**2n-BigInt(c)*65n)>=a*65n**2n,"tail polynomial");return z+C(vu*vu*52n*T,3n*a*64n**3n)}
let out=[],tc=new Map,highCache=new Map;
function high(A,B){let ka=A.p*O.length+A.q,kb=B.p*O.length+B.q,key=A.sp+":"+Math.min(ka,kb)+":"+Math.max(ka,kb);let old=highCache.get(key);if(old)return old;let X=outputs(A.p,A.q),Y=outputs(B.p,B.q),lo=0n,hi=0n,count=0;for(let [k,x]of X){if(!x.hi)continue;let y=Y.get(k);if(!y)continue;let K=A.sp+O[x.u].K+O[x.w].K;ck(K>=Kq&&K%2===Kp%2,"high K");let D=dK(K)*BigInt(x.den*y.den),u=vu*vu*T*BigInt(x.num*y.num);lo+=F(u,D);hi+=C(u,D);count++}let res={lo,hi,count};highCache.set(key,res);return res}
for(let sh of rep){let P=map.get(sh),n=P.length,pi=new Map(P.map((x,i)=>[pack(x),i])),Cmat=Array.from({length:n},()=>Array(n).fill(0n)),GL=Cmat.map(r=>r.slice()),GU=Cmat.map(r=>r.slice()),tailRows=Array(n).fill(0n),groups=new Map,low=new Map,inside=0,lowLinks=0,highLinks=0,groupPairs=0;
for(let [i,par] of P.entries()){let occ=new Set(par);for(let j=0;j<14;j++)for(let l=j+1;l<14;l++){let p=par[j],q=par[l],ss=par.filter((_,t)=>t!==j&&t!==l),sg=(-1)**(j+l-1),sp=Kp-O[p].K-O[q].K,d=dist(O[p],O[q]);if(O[p].s===O[q].s){ck(27720n%BigInt(d)===0n,"LCM");Cmat[i][i]-=27720n/BigInt(d)}
let s=pack(ss),g=groups.get(s)||[];g.push({i,p,q,sp,sg,dist:d});groups.set(s,g);
for(let x of outputs(p,q).values()){if(x.hi||occ.has(x.u)||occ.has(x.w))continue;let [key,sign]=child(ss,x.u,x.w,sg),j0=pi.get(key),num=x.num*sign;if(j0!==undefined){ck(Cmat[i][j0]===0n,"H duplicate");Cmat[i][j0]=27720n*BigInt(num)/BigInt(x.den);ck(Cmat[i][j0]*BigInt(x.den)===27720n*BigInt(num),"H denominator");inside++;continue}
let K=sp+O[x.u].K+O[x.w].K;ck(K>=Kq&&K%2===Kp%2,"low K");let c=low.get(key)||{K,V:[]};ck(c.K===K&&!c.V.some(y=>y.i===i),"low duplicate");c.V.push({i,num,den:x.den});low.set(key,c);lowLinks++}
}}
for(let g of groups.values()){for(let A of g){let z=tc.get(A.dist);if(z===undefined){z=tail(A.dist);tc.set(A.dist,z)}tailRows[A.i]+=BigInt(g.length)*z}
for(let j=0;j<g.length;j++)for(let l=j;l<g.length;l++){let A=g[j],B=g[l],v=high(A,B),sg=A.sg*B.sg,lo=sg>0?v.lo:-v.hi,hi=sg>0?v.hi:-v.lo;GL[A.i][B.i]+=lo;GU[A.i][B.i]+=hi;if(j!==l){GL[B.i][A.i]+=lo;GU[B.i][A.i]+=hi}else highLinks+=v.count;groupPairs++}}
for(let {K,V}of low.values())for(let A of V)for(let B of V){let D=dK(K)*BigInt(A.den*B.den),x=vu*vu*T*BigInt(A.num*B.num);GL[A.i][B.i]+=F(x,D);GU[A.i][B.i]+=C(x,D)}
let margins=[],matrix=[];
for(let i=0;i<n;i++)for(let j=0;j<n;j++)ck(Cmat[i][j]===Cmat[j][i]&&GL[i][j]===GL[j][i]&&GU[i][j]===GU[j][i],"Hermiticity");
if(M===6){for(let i=0;i<n;i++){let row=Cmat[i],d=BigInt(Kp)*k*T+self*T-E*T+F(vu*T*row[i],27720n)-GU[i][i]-tailRows[i],rad=0n,mr=0n,Mrow=[];for(let j=0;j<n;j++){if(i===j){Mrow.push(0n);continue}let x=row[j],l=F(x*(x<0n?vu:vl)*T,27720n)-GU[i][j],u=C(x*(x<0n?vl:vu)*T,27720n)-GL[i][j],z=F(l+u,2n);rad+=abs(l)>abs(u)?abs(l):abs(u);mr+=abs(l-z)>abs(u-z)?abs(l-z):abs(u-z);Mrow.push(z)}Mrow[i]=d-mr;matrix.push(Mrow);margins.push(d-rad)}}else{
let N=27720n*S,c=(E-(BigInt(Kp)*a+b))*27720n,scalar=(BigInt(Kp)*(k-a)+self-b)*27720n,du=vu-vl,R=Cmat.reduce((r,row)=>{let x=row.reduce((s,v)=>s+abs(v),0n);return x>r?x:r},0n),A=Cmat.map((r,i)=>r.map((v,j)=>vl*v+(i===j?scalar-du*R:0n))),amin=A.reduce((m,r,i)=>{let x=r[i]-r.reduce((s,v,j)=>s+(i===j?0n:abs(v)),0n);return m===null||x<m?x:m},null);ck(amin*2n>c,"polynomial monotonic");
let G=GL.map((r,i)=>r.map((v,j)=>i===j?GU[i][i]+tailRows[i]:(v+GU[i][j])/2n));for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i!==j){let l=abs(G[i][j]-GL[i][j]),u=abs(GU[i][j]-G[i][j]);G[i][i]+=l>u?l:u}
matrix=A.map((r,i)=>r.map((v,j)=>scale*(r.reduce((s,w,k)=>s+w*A[k][j],0n)-c*v)-c*N*G[i][j]));margins=matrix.map((r,i)=>r[i]-r.reduce((s,v,j)=>s+(i===j?0n:abs(v)),0n))
}
let min=margins.reduce((a,b)=>a<b?a:b);ck(min>0n,"nonpositive");
out.push({sh,n,min:String(min),margins:margins.map(String),lowChildren:low.size,lowLinks,highLinks,groups:groups.size,groupPairs,inside});
}
return{M,E:String(E),dims,sectors:map.size,types,cubic,rows:out}
}
if(typeof require!=="undefined"){const fs=require("fs"),dir=process.argv[2]||".",a=JSON.parse(fs.readFileSync(dir+"/spin-rows.json","utf8")),out=[];for(let [M,E]of [[6,200000000000n],[5,150000000000n]]){let z=spinAlt(M,E),w=a["M"+M];for(let r of z.rows){let q=w.rows.find(t=>t.sh===r.sh);if(!q||["n","lowChildren","lowLinks","highLinks","groups","groupPairs","inside"].some(k=>r[k]!==q[k]))throw Error("census mismatch");if(M===5&&JSON.stringify(r.margins)!==JSON.stringify(q.margins)||M===6&&BigInt(r.min)<BigInt(q.minG))throw Error("margin mismatch")}out.push(z)}console.log(JSON.stringify(out,null,2))}

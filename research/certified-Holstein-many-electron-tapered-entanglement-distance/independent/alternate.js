function audit(rows,raw,src){
const T=10n**12n,S=10n**50n, A=(n,d=1n)=>[n,d],sum=(x,y)=>[x[0]*y[1]+y[0]*x[1],x[1]*y[1]],neg=x=>[-x[0],x[1]],dif=(x,y)=>sum(x,neg(y)),mul=(x,y)=>[x[0]*y[0],x[1]*y[1]],div=(x,y)=>[x[0]*y[1],x[1]*y[0]],pos=x=>x[0]>=0n?x:A(0n),str=x=>x.map(String),floor=x=>x[0]*T/x[1];
const test=(x,m)=>{if(!x)throw Error(m)}, eq=(x,y)=>x[0]*y[1]===x[1]*y[0], ck=(a,b,m)=>test(eq(a,b.map(BigInt)),m);
function root(n){let a=0n,b=(n+1n)*S+1n;while(b-a>1n){let c=(a+b)/2n;if(c*c<=n*S*S)a=c;else b=c;}return [A(a,S),A(a*a===n*S*S?a:b,S)]}
let out=[];
let pins=[[-10291999438226n,-10291988626865n,-9763297828555n],[-8584533931550n,-8584287186261n,-8024142418337n],[-11550000000000n,-11388161391493n,-10691606481268n],[-12000000000000n,-10788619603198n,-10591796875000n]];
for(let i=0;i<4;i++){let x=rows[i],z=JSON.parse(raw[i].content),p=z.params,N=BigInt(p.spinless?p.N:p.N_up+p.N_dn),D=p.spinless?N:2n*N,K=A(2n*N),w=A(BigInt(p.w)),g=A(BigInt(2*p.g),2n);
test(raw[i].sha===src.sources[i].sha&&z.instance_id===x.instance&&p.t===1&&z.boundary===(i===2?'A':'P')&&N===BigInt(x.N)&&D===BigInt(x.D)&&z.n_sites===src.sources[i].n_sites&&p.w===x.w&&(p.spinless||p.N_up===2&&p.N_dn===2),'source');
let [L,U,E]=pins[i].map(n=>A(n,T));ck(L,x.L,'L');ck(U,x.U,'U');ck(E,x.sep,'sep');ck(K,x.K,'K');ck(g,x.g,'g');
let C=div(mul(A(2n),sum(sum(U,K),div(mul(A(2n*D),mul(g,g)),w))),w),delta=dif(E,U);ck(C,x.C,'C');ck(delta,x.delta,'delta');test(delta[0]>0n&&dif(U,L)[0]>=0n,'physical');
let sd=root(D),sc=root(128n),sdc=root(D*128n);for(let [a,b] of [[sd,x.sqrtD],[sc,x.sqrtCap],[sdc,x.sqrtDcap]])for(let j=0;j<2;j++)ck(a[j],b[j],'root');
let R=sum(dif(sum(K,mul(w,A(128n))),L),mul(mul(A(2n),g),sdc[1]));ck(R,x.Rupper,'range');
let margins=[],ticks=[];
for(let j=0;j<2;j++){let v=j?x.sharp:x.taper,prob=pos(dif(A(1n),div(C,A(j?129n:64n)))),err=div(mul(mul(g,sd[1]),C),j?mul(A(2n),sc[0]):A(32768n)),m=dif(mul(delta,prob),err),a=pos(m),dist=div(a,R);
ck(prob,v.prob,'prob');ck(err,v.errorUpper,'err');ck(m,v.rawMarginLower,'margin');ck(a,v.A,'A');ck(dist,v.distanceLower,'dist');
let t=floor(dist);test(t===BigInt(v.distanceTicks12)&&(t>=100000000n)===v.gate,'tick/gate');margins.push(str(m));ticks.push(String(t));
}test(ticks[0]===x.matchedGainTicks12&&x.matchedStrict&&ticks[1]==='0','matched');let gain=i===0?String(BigInt(ticks[0])-109096926n):null;test(gain===x.priorP4GainTicks12,'prior');out.push({instance:x.instance,source:raw[i].sha,C:str(C),delta:str(delta),rootD:sd.map(str),rootCap:sc.map(str),rootDcap:sdc.map(str),range:str(R),margins,ticks,priorGain:gain});}
return out;
}
if(typeof require==='function'&&require.main===module){let fs=require('fs');console.log(JSON.stringify(audit(...process.argv.slice(2).map(p=>JSON.parse(fs.readFileSync(p,'utf8')))),null,2));}

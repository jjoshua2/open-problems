function run(inputs,config){
let shapes={extended:build(old,half),local2:build(local2,[])};
for(let shape of Object.values(shapes))ck(proveH2(shape).bad.length===0,"H2");
let K=M(q(8,3),D(pi[1],sqrtI(q(2))[0])),G=M(q(5),sqrtI(q(2))[1]),rows=[];
for(let row of inputs.rows){
let z=shapes[row.shape],rho=P(row.scale),C=A(D(z.g0,rho),M(q(3,4),M(pow(rho,2),z.m2))),B=M(q(2),S(C,P(row.c))),Nsite=row.id?Number(row.id.split("_")[1]):null;
function f(d){let s=D(M(q(8),d),rho);if(cmp(s,z.contacts[0])>=0n)return [q(0),q(0)];let p=z.pieces[Number(s[0]/s[1])],H=hor(p,s),Hp=hor(p.slice(1).map((v,i)=>M(q(i+1),v)),s);return [D(M(q(2),H),d),D(M(q(2),S(H,M(s,Hp))),M(q(3),pow(d,4)))];}
let cache=[];
for(let i=25;i<=250;i++){let d=q(i,100),[u,v]=f(d);if(v[0]>0n){let y=pow(d,3),E=A(S(B,u),M(v,S(G,y))),E8=A(S(B,u),M(v,S(q(8),y)));if(E[0]<0n)throw Error("negative reserve");cache.push({d,u,v,y,E,E8})}}
let prior=row.id?inputs.prior.rows.find(x=>x.id===row.id):inputs.prior.tdl.find(x=>x.rs===row.rs);
for(let s of config.cutoffs){
let a=P(s),ya=pow(a,3),[ua]=f(a),mark=min(q(1),D(G,ya)),mark8=min(q(1),D(q(8),ya)),keplerOK=!Nsite||cmp(M(q(3*Nsite*Nsite),pow(pi[0],2)),pow(a,6))>0n,kepler=keplerOK?min(q(1),D(K,ya)):q(1),close=min(q(1),ua[0]?D(B,ua):q(1)),oldcore=prior.real.find(x=>cmp(P(x.b),a)===0n),oldClose=oldcore?min(close,P(oldcore.cap)):close;
if(row.rs==="infty"&&s==="5/4")oldClose=min(oldClose,P(".141037699621"));if(row.rs==="infty"&&s==="3/2")oldClose=min(oldClose,P(".732574000884"));
let Lrho=M(pow(rho,2),M(q(1,64),sum(z.b.map((v,i)=>M(abs(v),A(q((i-z.J)**2),q(1,2))))))),aq=["1/2","1","3/2"].map(t=>({Q:t,a:S(q(1),M(q(1,2),M(pow(P(t),2),Lrho)))}));ck(aq.every(x=>x.a[0]>0n),"q positivity");let far0=min(mark,kepler),res={close:{cap:oldClose,d:null},far:{cap:far0,d:null}},r8={close:{cap:oldClose,d:null},far:{cap:min(mark8,kepler),d:null}};
for(let c of cache){let side=cmp(a,c.d)<0n?"close":cmp(a,c.d)>0n?"far":null;if(!side)continue;let w=A(S(ua,c.u),M(c.v,S(ya,c.y)));if(w[0]<=0n)continue;for(let [map,n] of [[res,c.E],[r8,c.E8]]){let cap=D(n,w);if(cmp(cap,map[side].cap)<0n)map[side]={cap,d:c.d,w,n,v:c.v}}}
let ser=t=>Object.fromEntries(Object.entries(t).map(([k,v])=>[k,v===null?null:str(v)]));
rows.push({id:row.id||null,rs:row.rs,a:s,C:str(C),B:str(B),K:str(K),G:str(G),mark:str(mark),mark8:str(mark8),keplerOK,kepler:str(kepler),oldClose:str(oldClose),oldFar:str(far0),close:ser(res.close),far:ser(res.far),close8:ser(r8.close),far8:ser(r8.far),joint:res.far.d?aq.map(x=>({Q:x.Q,coefficient:str(D(x.a,res.far.w))})):[]});
}
}
return rows;}
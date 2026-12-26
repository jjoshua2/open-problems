function harmonic(rows,prior,config){
let out=[];for(let i=0;i<rows.length;i++){let x=rows[i],p=prior[Math.floor(i/config.cutoffs.length)],a=P(x.a),ya=pow(a,3),B=P(p.upper),G=P(x.G),best=P(x.oldFar),dstar=null,near=min(P(x.oldClose),M(a,B)),dn=null;
for(let j=25;j<=250;j++){let d=q(j,100),y=pow(d,3),v=D(q(1,3),pow(d,4)),u=D(q(1),d),w=A(S(D(q(1),a),u),M(v,S(ya,y))),num=A(S(B,u),M(v,S(G,y)));if(w[0]<=0n||num[0]<0n)continue;let cap=D(num,w);if(cmp(d,a)<0n&&cmp(cap,best)<0n){best=cap;dstar=d}if(cmp(d,a)>0n&&cmp(cap,near)<0n){near=cap;dn=d}}
out.push({id:x.id,rs:x.rs,a:x.a,far:str(best),far_d:dstar?str(dstar):null,near:str(near),near_d:dn?str(dn):null,newFarStrict:cmp(P(x.far.cap),best)<0n,newCloseStrict:cmp(P(x.close.cap),near)<0n})}
return out;}
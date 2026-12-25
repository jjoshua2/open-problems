function audit(I){
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b){let t=a%b;a=b;b=t}return a||1n}
function Q(x,y=1n){if(Array.isArray(x))return x;if(typeof x==='string'){if(x.includes('/')){let [a,b]=x.split('/');return Q(BigInt(a),BigInt(b))}if(x.includes('.')){let a=x.replace('.',''),n=x.length-x.indexOf('.')-1;return Q(BigInt(a),10n**BigInt(n))}}x=BigInt(x);y=BigInt(y);if(y<0n){x=-x;y=-y}let d=gcd(x,y);return[x/d,y/d]}
const add=(x,y)=>{x=Q(x);y=Q(y);return Q(x[0]*y[1]+x[1]*y[0],x[1]*y[1])},neg=x=>{x=Q(x);return[-x[0],x[1]]},sub=(x,y)=>add(x,neg(y)),mul=(x,y)=>{x=Q(x);y=Q(y);return Q(x[0]*y[0],x[1]*y[1])},div=(x,y)=>{y=Q(y);return mul(x,Q(y[1],y[0]))},cmp=(x,y)=>{x=Q(x);y=Q(y);let z=x[0]*y[1]-x[1]*y[0];return z<0n?-1:z>0n?1:0},max=(...x)=>x.reduce((a,b)=>cmp(a,b)>=0?a:b),min=(...x)=>x.reduce((a,b)=>cmp(a,b)<=0?a:b),str=x=>{x=Q(x);return x[1]===1n?String(x[0]):x[0]+'/'+x[1]},eq=(a,b)=>cmp(a,b)===0;
function check(x,m){if(!x)throw Error(m)}
let models=new Map;const key=(n,u,t)=>[str(n),str(u),str(t)].join(':'),id=(n,u)=>str(n)+':'+str(u);
let G=new Map(Object.entries(I.g)),KF=new Map(Object.entries(I.kf)),H=new Map(I.high.map(r=>[key(r.n,r.U,r.T),r])),L=new Map(I.low.map(r=>[key(r.n,r.U,r.T),r])),D0=new Map(I.ground.map(r=>[id(r.n,r.U),r]));
function logUnit(x){let z=div(sub(x,1),add(x,1)),z2=mul(z,z),v=z,s=Q(0);for(let k=0;k<100;k++){s=add(s,div(v,2*k+1));v=mul(v,z2)}let lo=mul(2,s),hi=add(lo,div(mul(2,v),mul(201,sub(1,z2))));return[lo,hi]}
let ln2=logUnit(Q(2));
function logBound(x){let k=0;x=Q(x);while(cmp(x,1)<0){x=mul(x,2);k--}while(cmp(x,2)>0){x=div(x,2);k++}let [l,h]=logUnit(x);return[add(l,mul(k,ln2[k<0?1:0])),add(h,mul(k,ln2[k<0?0:1]))]}
let entropy=new Map;
for(let n of ['3/10','3/5','7/8','1']){let p=div(n,2),q=sub(1,p);entropy.set(n,mul(-2,add(mul(p,logBound(p)[0]),mul(q,logBound(q)[0]))));}
let seen=0;
for(let r of I.table){
 let {n,U:u,T:t}=r;check(G.has(id(n,u)),'actual model');let d0=div(mul(n,n),4);let d=r.D.map(Q),k=r.K.map(Q),e=r.E.map(Q);
 if(cmp(t,1)>=0){let x=H.get(key(n,u,t));check(x,'missing high');let z=x.new;for(let [p,v]of [[d,z.slice(0,2)],[k,z.slice(4,6)],[e,z.slice(6,8)],[r.S,z.slice(2,4)]])check(p.every((a,i)=>eq(a,v[i])),'high mismatch');}
 else{let cr=L.get(key(n,u,t));check(cr,'missing low');let a=Q(cr.canonical_reference.d_lower),b=min(d0,Q(cr.canonical_reference.d_upper));let [el,eu]=G.get(id(n,u)).map(Q);
 if(eq(t,0)){
 let g=D0.get(id(n,u));check(g,'missing ground');a=max(a,g.D_min);b=min(b,g.D_max);let anchors=[[Q(0),Q(KF.get(n))]];for(let [key,vals]of G){let [nn,uu]=key.split(':');if(nn===n){anchors.push([Q(uu),Q(vals[0])]);if(n==='1')anchors.push([neg(uu),sub(vals[0],div(uu,2))]);}}
 for(let [v,l]of anchors){if(cmp(v,u)>0)a=max(a,div(sub(l,eu),sub(v,u)));if(cmp(v,u)<0)b=min(b,div(sub(eu,l),sub(u,v)));}check(r.S===null,'ground entropy assumption');
 }else{check(eq(r.S[0],0)&&cmp(r.S[1],entropy.get(n))>=0,'entropy upper cannot prove');eu=min(add(eu,mul(t,r.S[1])),mul(u,d0));}
 let kl=max(Q(KF.get(n)),sub(el,mul(u,b))),kh=min(Q(0),sub(eu,mul(u,a)));
 for(let [a1,b1]of [[d,[a,b]],[k,[kl,kh]],[e,[el,eu]]])check(a1.every((x,i)=>eq(x,b1[i])),'low endpoint mismatch '+key(n,u,t));
 }
 check(cmp(d[0],0)>=0&&cmp(d[1],d0)<=0&&cmp(d[0],d[1])<=0,'D interval');
 check(cmp(k[1],0)<=0&&cmp(k[0],k[1])<=0&&cmp(e[0],e[1])<=0,'K E interval');
 let m=id(n,u);if(!models.has(m))models.set(m,[]);models.get(m).push(r);seen++;
}
let pairs=new Map(I.pairs.map(p=>[id(p.n,p.U)+':'+p.cold+':'+p.hot,p]));let counts={D:[0,0,0],K:[0,0,0],E:[0,0,0]},comp=0;
for(let [m,rs]of models){rs.sort((a,b)=>cmp(a.T,b.T));check(rs.length===11&&rs.map(r=>r.T).join(',')==='0,1/100,1/40,1/20,1/10,1/5,1/2,1,2,4,8','time grid');
 for(let i=0;i<rs.length;i++)for(let j=i+1;j<rs.length;j++){
 let a=rs[i],b=rs[j],old=pairs.get(m+':'+a.T+':'+b.T);check(old,'missing named pair');let r={};
 for(let f of ['D','K','E']){let x=sub(b[f][0],a[f][1]),y=sub(a[f][0],b[f][1]);let st=cmp(x,0)>0?'increase':cmp(y,0)>0?'decrease':'overlap';r[f]={status:st,margin:str(max(Q(0),x,y))};counts[f][st==='increase'?0:st==='decrease'?1:2]++;}
 function reverse(s){return s==='increase'?'decrease':s==='decrease'?'increase':'overlap'}
 r.single_probability={status:reverse(r.D.status),margin:str(mul(2,r.D.margin))};r.charge_variance={status:r.D.status,margin:str(mul(2,r.D.margin))};r.mean_real_NN_hop={status:reverse(r.K.status),margin:str(div(r.K.margin,8))};
 for(let f in r)check(r[f].status===old.result[f].status&&eq(r[f].margin,old.result[f].margin),'pair mismatch '+m+':'+a.T+':'+b.T+' '+f);
 check(old.uses_high_pressure===(cmp(b.T,1)>=0),'pressure source flag');for(let f of ['D','K','E'])if(r[f].status!=='overlap')check(old.uses_high_pressure,'unexpected prior strict');comp++;
 }}
check(seen===77&&comp===385&&pairs.size===385&&models.size===7,'total count');
return {intervals:seen,pairs:comp,counts,entropy_independent:'100-term rational atanh remainder, four densities',example:pairs.get('1:12:1:8').result};
}
if(typeof module!=="undefined"&&module.exports){module.exports=audit;if(require.main===module)console.log(JSON.stringify(audit(JSON.parse(require("fs").readFileSync(process.argv[2],"utf8")))));}

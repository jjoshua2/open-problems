function audit(F){
const I=JSON.parse(F['input.json']),E=JSON.parse(F['expected.json']),assert=(p,s)=>{if(!p)throw Error(s)};
const pop=x=>{let n=0;while(x){x&=x-1;n++}return n}, words=(n,k)=>{let a=[],m=(1<<k)-1;while(m<1<<n){a.push(m);let c=m&-m,r=m+c;m=(((r^m)>>>2)/c|0)|r}return a};
const S=words(20,10),T=words(10,5),idx=new Int32Array(1<<20).fill(-1);S.forEach((m,i)=>idx[m]=i);
const dot=(a,b)=>a.reduce((z,x,i)=>z+x*b[i],0n);
function apply(q,edges){let r=q.map(()=>0n);for(let i=0;i<S.length;i++){let m=S[i],diag=0;for(let [a,b,w] of edges){let s=(m>>a&1)===(m>>b&1);diag+=s?w:-w;if(!s){let t=idx[m^(1<<a)^(1<<b)];if(i<t){r[i]+=2n*BigInt(w)*q[t];r[t]+=2n*BigInt(w)*q[i]}}}r[i]+=BigInt(diag)*q[i]}return r}
let mats=[],rays=[],fixed=[];
for(let s of I.seeds){let j=s.j,Q=s.q.map(BigInt),inE=[],seam=[],i10=new Map(T.map((m,i)=>[m,i]));assert(Q.every((q,i)=>q===-Q[Q.length-1-i]),'flip');
 for(let a=0;a<20;a++)for(let b=a+1;b<20;b++){let d=b-a;if(d>2)continue;let e=[a,b,d===1?10:j];(a<10&&b>=10?seam:inE).push(e)}
 let A=S.map(m=>(Q[i10.get(m&1023)]||0n)*(Q[i10.get(m>>10)]||0n)),B=apply(A,seam),C=apply(B,inE),D=apply(B,seam),V=[A,B,C,D];
 assert(V.every(q=>q.every((x,i)=>x===q[q.length-1-i])),'even flip');
 let G=V.map(q=>V.map(p=>dot(q,p))),H=V.map(q=>{let h=apply(q,[...inE,...seam]);return V.map(p=>dot(h,p))});
 let r=E.matrices.find(x=>x.j===j);assert(G.flat().map(String).join()===r.G.flat().join()&&H.flat().map(String).join()===r.H.flat().join(),'matrix');
 let a=0,b=0;for(let u=0;u<100;u++)for(let d=1;d<=2;d++){let v=(u+d)%100;if(Math.floor(u/20)===Math.floor(v/20))a++;else b++}assert(a===185&&b===15&&inE.length===34&&seam.length===3,'geometry');
 const ray=v=>{let q=v.map(BigInt),n=0n,h=0n;for(let a=0;a<4;a++)for(let b=0;b<4;b++){n+=q[a]*G[a][b]*q[b];h+=q[a]*H[a][b]*q[b]}assert(n>0n,'norm');return {norm:String(n),energy:String(h)}};
 let k=I.seeds.indexOf(s),rr=I.selected[k].map(ray),ff=ray(I.fixed);for(let t=0;t<3;t++){assert(rr[t].norm===E.rays[k].rows[t].norm&&rr[t].energy===E.rays[k].rows[t].energy,'ray');if(t)assert(BigInt(rr[t].energy)*BigInt(rr[t-1].norm)<BigInt(rr[t-1].energy)*BigInt(rr[t].norm),'strict')}
 assert(ff.norm===E.fixed[k].norm&&ff.energy===E.fixed[k].energy,'fixed');let base=E.baseRows[k].U.map(BigInt),gain=BigInt(ff.energy)*base[1]*100n<800n*BigInt(ff.norm)*base[0];assert(gain===(j!==6),'transfer');
 mats.push({j,G:G.map(x=>x.map(String)),H:H.map(x=>x.map(String)),inner:a,outer:b});rays.push(rr);fixed.push({...ff,j,gain})
}
return {mats,rays,fixed}
}
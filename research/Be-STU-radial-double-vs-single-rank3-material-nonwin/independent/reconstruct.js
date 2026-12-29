function reconstruct(a,peer){
const S=10n**35n,D=10n**15n,F=(x,y)=>x>=0n?x/y:-((-x+y-1n)/y),C=(x,y)=>-F(-x,y),z=[0n,0n],add=(a,b)=>[a[0]+b[0],a[1]+b[1]],sum=(...v)=>v.reduce(add,z),mul=(a,b)=>{let t=a.flatMap(x=>b.map(y=>x*y));return[F(t.reduce((a,b)=>a<b?a:b),S),C(t.reduce((a,b)=>a>b?a:b),S)]},sc=(a,n,d=1)=>mul(a,[F(BigInt(n)*S,BigInt(d)),C(BigInt(n)*S,BigInt(d))]),read=x=>x.map(BigInt),H=a.onebody,K=k=>read(a.kernels[k].value),ns=read(H.ss.N),np=read(H.pp.N),nt=read(H.tt.N),o=read(H.st.N),hs=read(H.ss.H),hp=read(H.pp.H),ht=read(H.tt.H),hst=read(H.st.H),out={};
for(let mode of ['double','single']){
let A=sc(mul(hs,ns),2),B=sc(mul(hp,np),2),aa=add(A,K('ss_ss_0')),bb=add(sc(add(B,K('pp_pp_0')),1,3),sc(K('pp_pp_2'),2,15)),ab=sc(K('sp_sp_1'),1,3),ac,bc,cc;
if(mode==='double'){ac=add(sc(mul(hst,o),2),K('st_st_0'));bc=sc(K('pt_pt_1'),1,3);cc=add(sc(mul(ht,nt),2),K('tt_tt_0'))}
else{ac=sc(sum(mul(hs,o),mul(hst,ns),K('ss_st_0')),2);bc=sc(K('sp_pt_1'),2,3);cc=sum(sc(add(mul(hs,nt),mul(ht,ns)),2),sc(mul(hst,o),4),sc(add(K('ss_tt_0'),K('st_st_0')),2))}
let M=[[aa,ab,ac],[ab,bb,bc],[ac,bc,cc]],num=z,q=a.arms[mode].q.map(BigInt);
for(let i=0;i<3;i++)for(let j=0;j<3;j++){let [l,u]=peer.arms[mode].Hmatrix[i][j].map(BigInt);if(M[i][j][0]*D>l||M[i][j][1]*D<u)throw Error('H matrix not nested');num=add(num,sc(M[i][j],q[i]*q[j]))}
if(num.map(String).join()!==a.arms[mode].H.join())throw Error('author scalar numerator mismatch');
out[mode]={Hmatrix:M,Hnum:num}
}
return JSON.parse(JSON.stringify(out,(_,v)=>typeof v==='bigint'?String(v):v))
}
if(typeof module!=='undefined'&&require.main===module){let fs=require('fs'),r=x=>JSON.parse(fs.readFileSync(x));console.log(JSON.stringify(reconstruct(r('rows.json'),r('peer-rows.json')),null,2))}

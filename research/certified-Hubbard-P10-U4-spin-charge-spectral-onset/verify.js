const ck=(v,m)=>{if(!v)throw Error(m)},bi=BigInt,pc=x=>{let c=0;while(x){x&=x-1;c++}return c};
function localCAR(){
 const zero=n=>Array.from({length:n},()=>Array(n).fill(0)),add=(a,b)=>a.map((r,i)=>r.map((v,j)=>v+b[i][j])),scale=(a,q)=>a.map(r=>r.map(v=>v*q)),mul=(a,b)=>a.map(r=>r.map((_,j)=>r.reduce((s,v,k)=>s+v*b[k][j],0))),comm=(a,b)=>add(mul(a,b),scale(mul(b,a),-1)),diag=(n,f)=>zero(n).map((r,i)=>r.map((_,j)=>i===j?f(i):0)),op=(n,terms)=>{let a=zero(n);for(let w=0;w<n;w++)for(let [coef,ops]of terms){let x=w,v=coef;for(let [mode,cre]of ops.slice().reverse()){if(Boolean(x&(1<<mode))===cre){v=0;break}if(pc(x&((1<<mode)-1))%2)v=-v;x^=1<<mode}a[x][w]+=v}return a};
 let tests=0,checks=[];function eq(a,b,name){for(let i=0;i<a.length;i++)for(let j=0;j<a.length;j++){ck(a[i][j]===b[i][j],name+' '+i+','+j);tests++}checks.push(name)}
 const sz2=diag(4,w=>(w&1)-((w>>1)&1)),ez2=diag(4,w=>pc(w)-1),sp=op(4,[[1,[[0,true],[1,false]]]]),sm=op(4,[[1,[[1,true],[0,false]]]]),ep=op(4,[[1,[[0,true],[1,true]]]]),em=op(4,[[1,[[1,false],[0,false]]]]);
 eq(comm(sp,sm),sz2,'local spin algebra');eq(comm(ep,em),ez2,'local eta algebra');eq(comm(sz2,sp),scale(sp,2),'spin z plus');eq(comm(sz2,sm),scale(sm,-2),'spin z minus');eq(comm(ez2,ep),scale(ep,2),'eta z plus');eq(comm(ez2,em),scale(em,-2),'eta z minus');
 eq(comm(sm,comm(sp,sz2)),scale(sz2,2),'spin double commutator');eq(comm(em,comm(ep,ez2)),scale(ez2,2),'eta double commutator');
 eq(comm(ep,sz2),zero(4),'M eta scalar plus');eq(comm(em,sz2),zero(4),'M eta scalar minus');eq(comm(sp,ez2),zero(4),'C spin scalar plus');eq(comm(sm,ez2),zero(4),'C spin scalar minus');
 let K=op(16,[[-1,[[0,true],[2,false]]],[-1,[[2,true],[0,false]]],[-1,[[1,true],[3,false]]],[-1,[[3,true],[1,false]]]]),D=diag(16,w=>4*(Number((w&3)===3)+Number((w&12)===12)));
 let E=op(16,[[1,[[1,false],[0,false]]],[-1,[[3,false],[2,false]]]]),S=op(16,[[1,[[1,true],[0,false]]],[1,[[3,true],[2,false]]]]);
 eq(comm(K,E),zero(16),'opposite-site staggered eta hopping');eq(comm(D,E),scale(E,-4),'onsite eta lowering energy');eq(comm(add(K,D),S),zero(16),'spin invariance bond');
 ck(tests<=1024,'local exact entry cap');return {tests,checks,siteModes:'up,down',bondModes:'site0_up,site0_down,site1_up,site1_down',physicalEvenRingBonds:10,sourceSeamOppositeStagger:true}
}
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,Q=(a,b=1n)=>{a=bi(a);b=bi(b);if(b<0n){a=-a;b=-b}ck(b>0n,'den');let g=gcd(a,b);return[a/g,b/g]},plus=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),minus=(a,b)=>plus(a,Q(-b[0],b[1])),times=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],str=a=>a.map(String).join('/'),T=10n**15n,floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ceil=(a,b)=>-floor(-a,b),tick=a=>[String(floor(a[0]*T,a[1])),String(ceil(a[0]*T,a[1]))],row=a=>({exact:str(a),outward15:tick(a)});
function evaluate(src,response,plate,m2){
 ck(src.instance_id==='Hubbard/chain_10_P_5_4'&&src.model==='Hubbard'&&src.n_sites===10&&src.boundary==='P'&&src.params.Nf===5&&src.params.U===4,'actual source');
 let car=localCAR();for(let i=0;i<10;i++)ck((-1)**i===-((-1)**((i+1)%10)),'opposite staggered seam');
 ck(response.N===63504&&response.priorCheck.temple[1]==='-5834322635772544','prior static and neutral');
 const W=Q(bi(response.spin.Wu),T),chiM=Q(bi(response.spin.L),T),chiC=Q(bi(response.charge.L),T),ground=Q(bi(response.priorCheck.temple[1]),T),L8=Q(...plate.exact.cert.rowMinimum.map(bi)),L2=Q(bi(m2.find(r=>r.k===1000).L),10n**12n),generic=Q(2323198956n,10n**12n);
 ck(str(L8)==='-55288/6915'&&plate.exact.info.dim===44100&&plate.exact.info.edges===470400,'prior N8 exact floor');
 ck(str(L2)==='-2281698532401/500000000000'&&m2.find(r=>r.k===3000).L===m2.find(r=>r.k===1000).L,'prior S2 floor');
 ck(cmp(chiM,Q(0))>0n&&cmp(chiC,Q(0))>0n,'nonempty positive responses');
 const M=div(W,times(Q(5),chiM)),eta=minus(plus(L8,Q(4)),ground),spin2=minus(L2,ground),difference=minus(eta,M),matched=minus(generic,M),S2margin=minus(spin2,M);
 return {localCAR:car,spinMassUpper:row(W),spinChiLower:row(chiM),chargeChiLower:row(chiC),groundUpper:row(ground),N8Floor:row(L8),Sge2Floor:row(L2),spinBrightUpper:row(M),chargeBrightLower:row(eta),chargeMinusSpin:row(difference),matchedChargeLower:row(generic),matchedDifference:row(matched),Sge2ExcitationLower:row(spin2),Sge2MinusSpinUpper:row(S2margin),etaGe1MinusSpinUpper:row(difference),primaryPass:cmp(difference,Q(1))>=0n,matchedNoncertifies:cmp(matched,Q(1))<0n,secondaryEtaPass:cmp(difference,Q(1,2))>=0n,secondarySpinPass:cmp(S2margin,Q(1,2))>=0n}
}

if(typeof require==='function'&&typeof module==='object'&&require.main===module){
 const fs=require('fs'),p=require('path'),crypto=require('crypto'),dir=process.argv[2],read=sha=>{const b=fs.readFileSync(p.join(dir,sha)),h=crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');ck(h===sha,'input SHA '+sha);return b.toString('utf8')};
 const a=JSON.parse(read('0f7580dc9cae6387e9533982794e7f2461d4268a')),b=JSON.parse(read('5301d462840a936c781a057609cfd5c548da2d7b')),c=JSON.parse(read('54cfc2f7e6aa755f5e1d52ead44ce99ac2f66783'));
 ck(a.rows==='97ca512c7e3fd039894a4c9dc15931bb97806517'&&a.priorPeer==='8ed973d508ca891f31ffc8e436860be53db471e0'&&read(a.note).includes('Independent full PASS'),'response peer');
 ck(b.status==='Independent exact PASS'&&b.author==='8a0814374cf383d8d5a0c31664407733647c4f74','N8 peer');
 ck(read('e1edac3f6a9d2cd161931f8e23d9102910a43112').includes('Independent FULL PASS')&&JSON.stringify(c).includes('71d86e144ff3a809631f140a07404efc8390a712'),'M2 peer');
 ck(read(a.priorPeer).includes('Independent FULL PASS'),'neutral peer');
 console.log(JSON.stringify(evaluate(...['d43c4917b733caa9803f026733c8a85cb911d4e2','97ca512c7e3fd039894a4c9dc15931bb97806517','db2eb44060b69c7bcac8c9795c1caea28d616df4','71d86e144ff3a809631f140a07404efc8390a712'].map(x=>JSON.parse(read(x)))),null,2));
}

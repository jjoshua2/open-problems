function audit(a){const ok=(x,m)=>{if(!x)throw Error(m)},S=10n**12n,Q=10n**18n,N=6,w=4n,U=62320536024023n,E=U-w*S;
 // Degenerate oscillator orbitals indexed by shell label, enumerate distinct triples.
 let orbitals=[];for(let n=0;n<=3;n++)for(let i=0;i<=n;i++)orbitals.push([i,n-i,n+1]);let mins=100,attain=0,triples=0;
 for(let i=0;i<orbitals.length;i++)for(let j=i+1;j<orbitals.length;j++)for(let k=j+1;k<orbitals.length;k++){let e=orbitals[i][2]+orbitals[j][2]+orbitals[k][2];triples++;if(e<mins){mins=e;attain=1}else if(e===mins)attain++}
 ok(mins===5&&attain===1,'pauli'); // higher shells cannot give smaller sum since each >=5
 let P=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>(i===j?N:0)-1)),J=Array.from({length:N},()=>Array(N).fill(1)),tr=P.reduce((s,r,i)=>s+r[i],0);
 function mul(a,b){return a.map((r,i)=>r.map((_,j)=>r.reduce((v,x,k)=>v+x*b[k][j],0)))}
 let PP=mul(P,P),PJ=mul(P,J);for(let i=0;i<N;i++)for(let j=0;j<N;j++){ok(PP[i][j]===N*P[i][j]&&PJ[i][j]===0,'relative projector')}
 ok(tr===N*(N-1),'rank');let pauli=BigInt(2*mins-1),dim=BigInt(tr/N);
 // COM x^2 φ0 = (φ0+sqrt(2)φ2)/(2w); y subtraction cancels vacuum,
 // squared amplitudes each 2/(4w^2), sum 1/w²; shift 2w.
 const ticks=(n,d)=>{let x=n*Q;return[String(x/d),String((x+d-1n)/d)]};
 function comparison(k,den){let n=k*k*S;return{radiusLowerEnvelope:ticks(n,den),intrinsicFsumLowerEnvelope:ticks(2n*n,den),ratioLowerEnvelope:ticks(w*n,den),gate:w*n>=5n*den}}
 let p=comparison(pauli,E),d=comparison(dim,E),v=comparison(pauli,2n*E);
 for(let [name,r] of [['pauli',p],['dimension',d]])ok(JSON.stringify(r)===JSON.stringify(a[name]),name);
 ok(JSON.stringify(v.ratioLowerEnvelope)===JSON.stringify(a.noVirialPauli.ratioLowerEnvelope)&&v.gate===a.noVirialPauli.gate,'no virial');
 ok(p.gate&&!d.gate&&!v.gate,'gates');
 return {orbitals,triples,attain,minimumSpecies:mins,relativeProjectorNumerator:P,relativeProjectorDenominator:N,relativeRank:tr/N,Utick:String(U),ErelTick:String(E),COM:{weight:'1/16',delta:'8',fsum:'1/2'},pauli:p,dimension:d,noVirialPauli:{ratioLowerEnvelope:v.ratioLowerEnvelope,gate:v.gate},scale:String(Q)};
}
if(typeof module!=='undefined')module.exports=audit;

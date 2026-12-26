function endpoints(prior){
let out=[],b=10n**11n,g=316227766017n,S=2700n*b*b,wn=[2n,3n,3n,2n],dn=[1n,26n,26n,1n],g2=g*g,gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a},frac=(a,b)=>{let g=gcd(a,b);return [String(a/g),String(b/g)]};
for(let U of [1,2]){let W=wn.map(w=>w*S/10n),D=dn.map(d=>d*S*(2n*g2-5n*BigInt(U)*b*b)/(540n*b*b)),u=W.map((w,i)=>2n*(w*g2/(5n*b*b)-D[i])),mu=W.map((w,i)=>-w*g2/(5n*b*b)-D[i]),shift=mu.reduce((a,b)=>a+b,0n);if(shift!==S*(5n*BigInt(U)*b*b-4n*g2)/(10n*b*b)||u.reduce((a,b)=>a+b,0n)!==BigInt(U)*S||W.reduce((a,b)=>a+b,0n)!==S)throw Error("sum");
for(let [N,bc]of [[32,"A"],[32,"O"],[504,"A"]]){let closed=bc==="A",covers=[],counts=[0,0,0,0,0];for(let a=-3;a<N;a++){if(closed&&a<0)continue;let sites=[];for(let j=0;j<4;j++){let i=a+j;if(!closed&&(i<0||i>=N))continue;sites.push({i:(i+N)%N,j});}covers.push(sites);counts[sites.length]++;}
for(let i=0;i<N;i++){let roles=covers.flatMap(x=>x.filter(y=>y.i===i).map(y=>y.j)).sort();if(String(roles)!=="0,1,2,3")throw Error("role");}
for(let i=0;i<N-(closed?0:1);i++){let j=(i+1)%N,c=covers.filter(x=>x.some((v,h)=>h+1<x.length&&v.i===i&&x[h+1].i===j)).length;if(c!==3)throw Error("edges");}
if(!closed&&String(counts)!=="0,2,2,2,29")throw Error("clipped");let penalty=U===1?[0,0,464,552,640]:[0,0,486,569,730],n=BigInt(N),lo=shift*n*1000n-S*counts.reduce((a,c,k)=>a+BigInt(c*penalty[k]),0n),den=1000n*S;let id="HubbardHolstein/chain_"+N+"_"+bc+"_e"+N+"_U"+U+"_w5_g3.16228",line=prior.find(x=>x.startsWith(id+","));if(!line)throw Error("prior");let [a,b]=line.split(",")[1].split("/").map(BigInt),gain=lo*b-a*den*n;
out.push({U,N,bc,id,total:frac(lo,den),site:frac(lo,den*n),prior:[String(a),String(b)],gain:frac(gain,den*n*b),strict:gain>0n,counts});
}}return out;
}
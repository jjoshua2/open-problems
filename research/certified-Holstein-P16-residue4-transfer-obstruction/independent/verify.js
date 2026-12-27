
function p16Independent(q){
 const N=16,M=8,G=4,S=1000000n,pc=new Uint8Array(1<<16);for(let i=1;i<pc.length;i++)pc[i]=pc[i>>1]+(i&1);
 let masks=[];for(let m=0;m<pc.length;m++)if(pc[m]===3)masks.push(m);let mi=new Map(masks.map((m,i)=>[m,i]));
 let tuples=[];for(let a=0;a<=8;a++)for(let b=0;b<=8-a;b++)for(let c=0;c<=8-a-b;c++)for(let d=0;d<=8-a-b-c;d++)tuples.push([a,b,c,d]);let K=tuples.length,ti=new Map(tuples.map((a,i)=>[a.join(","),i])),rot=[-1,0,1].map(shift=>tuples.map(a=>{let z=Array(4);for(let j=0;j<4;j++)z[(j+shift+4)%4]=a[j];return ti.get(z.join(","))})),rank=tuples.map(x=>x.reduce((a,b)=>a+b,0));if(masks.length!==560||K!==495||q.length!==masks.length*K)throw Error("dimension");
 const lower=tuples.map(a=>a.map((v,j)=>{if(!v)return-1;let z=a.slice();z[j]--;return ti.get(z.join(","))}));
 function apply(mask,from,to){if(!(mask>>from&1)||(mask>>to&1))return null;let x=mask^(1<<from),sg=(pc[mask&((1<<from)-1)]+pc[x&((1<<to)-1)])&1?-1:1;return{x:x|(1<<to),sg}}
 function translate(mask,shift){let dest=0,prev=[],sg=1;for(let j=0;j<16;j++)if(mask>>j&1){let k=(j+shift+16)%16;for(let l of prev)if(l>k)sg=-sg;prev.push(k);dest|=1<<k}return{dest,sg}}
 let edges=[],src=[],signChecks=0;for(let a of masks){let rows=new Map,add=(i,sh)=>{let key=i+":"+sh;rows.set(key,(rows.get(key)||0)+1)};for(let j=0;j<16;j++)if(a>>j&1)for(let d of [-1,1]){let to=(j+d+16)%16,r=apply(a,j,to);if(r){if(r.sg!==1)throw Error("CAR");signChecks++;add(mi.get(r.x),0)}}
 for(let d of [-1,1]){let to=(d+16)%16,r=apply(1,0,to);if(r.sg!==1)throw Error("down sign");let u=translate(a,-d),v=translate(r.x,-d);if(u.sg!==1||v.sg!==1||v.dest!==1)throw Error("translation sign");signChecks++;add(mi.get(u.dest),-d)}
 edges.push([...rows].map(([key,mul])=>{let [i,sh]=key.split(":").map(Number);return{i,sh,mul}}));let sq=[0,0,0,0];for(let j=0;j<16;j++){let n=(a>>j&1)+ +(j===0);sq[j%4]+=n*n}src.push(sq);
 }
 for(let i=0;i<edges.length;i++)for(let {i:j,sh,mul}of edges[i])if(edges[j].find(x=>x.i===i&&x.sh===-sh)?.mul!==mul)throw Error("reciprocity");
 function isqrt(x){let lo=0n,hi=1n;while(hi*hi<=x)hi*=2n;while(hi-lo>1n){let m=(hi+lo)/2n;if(m*m<=x)lo=m;else hi=m}return lo}
 let sq=Array.from({length:50},(_,n)=>isqrt(BigInt(n)*S*S)),norm=0n,diag=0n,hop=0n,ph=0n,hops=0,phon=0,zeros=0,max=0;
 for(let i=0;i<masks.length;i++)for(let k=0;k<K;k++){let id=i*K+k,x=BigInt(q[id]);if(x<0n)throw Error("q sign");if(x===0n)zeros++;max=Math.max(max,q[id]);norm+=x*x;diag+=BigInt(rank[k])*x*x*S;
 for(let {i:j,sh,mul}of edges[i]){let to=j*K+rot[sh+1][k];if(to===id)throw Error("loop");if(id<to){hop-=2n*S*BigInt(mul)*x*BigInt(q[to]);hops+=2*mul}}
 for(let h=0;h<4;h++)if(lower[k][h]>=0){let n=src[i][h]*tuples[k][h];let a=sq[n];if(a*a>BigInt(n)*S*S||(a+1n)**2n<=BigInt(n)*S*S)throw Error("sqrt");ph-=2n*a*x*BigInt(q[i*K+lower[k][h]]);phon++}
 }
 let num=diag+hop+ph,den=norm*S,gate=-10683450489320n;return{dim:q.length,hops,phon,norm:String(norm),diag:String(diag),hop:String(hop),ph:String(ph),num:String(num),den:String(den),upper:Number(num)/Number(den),negativeGate:num*1000000000000n<gate*den,gateMarginNumerator:String(gate*den-num*1000000000000n),signChecks,zeros,max}
}

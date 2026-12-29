function audit(){
const S=1000000000000n,K=5226250000000n,E=-11965562034400n;function ceil(a,b){if(b<=0n)throw Error('den');return a>=0n?(a+b-1n)/b:a/b}
let d=40n*S-K-E;const reserves=[[40,d.toString()]];for(let r=39;r>=0;r--){d=ceil((BigInt(r)*S-K-E)*d-9n*BigInt(r+1)*S*S,d);reserves.push([r,d.toString()]);if(d<=0n)break}
if(K*K>=16n*S*S+8n*1414213500000n*S||1414213500000n**2n>=2n*S*S)throw Error('K lower');
const masks=[];for(let m=0;m<256;m++){let k=0;for(let i=0;i<8;i++)k+=(m>>i)&1;if(k===4)masks.push(m)}let hops=0,seam=0;for(const m of masks)for(let a=0;a<8;a++)for(const dx of [-1,1]){const b=(a+dx+8)%8;if(!((m>>a)&1)||((m>>b)&1))continue;let z=0;for(let c=Math.min(a,b)+1;c<Math.max(a,b);c++)z+=(m>>c)&1;const wrap=Math.abs(a-b)===7;if(wrap)seam++;if((z+(wrap?1:0))%2!==0)throw Error('sign');hops++}
const M=16,terms=[];const acc=Array(M+1).fill(0n);for(const sign of [1,-1])for(let shift=0;shift<8;shift++){
 const p=Array.from({length:8},(_,i)=>(sign*i+shift+8)%8),seen=new Set(),cycles=[];for(let i=0;i<8;i++)if(!seen.has(i)){let j=i,k=0;do{seen.add(j);k++;j=p[j]}while(j!==i);cycles.push(k)}
 let fixed=0;for(const m of masks){let n=0;for(let i=0;i<8;i++)n|=((m>>i)&1)<<p[i];if(n===m)fixed++}
 let v=Array(M+1).fill(0n);v[0]=1n;for(const c of cycles)for(let r=c;r<=M;r++)v[r]+=v[r-c];for(let r=0;r<=M;r++)acc[r]+=BigInt(fixed)*v[r];terms.push({sign,shift,cycles,fixed});
}
let cum=0n;const rows=[];function C(n,k){let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n-i+1)/BigInt(i);return a}for(let r=0;r<=M;r++){if(acc[r]%16n)throw Error('Burnside');cum+=acc[r]/16n;rows.push({M:r,top:(acc[r]/16n).toString(),all:cum.toString(),expanded:(70n*C(r+8,8)).toString(),expandedTop:(70n*C(r+7,7)).toString(),relativeExpanded:(70n*C(r+7,7)).toString()})}
return {masks:masks.length,hops,seam,reserves,terms,rows};}
if(typeof module!=='undefined')console.log(JSON.stringify(audit(),null,2));

function audit(){
const S=10n**12n,E=-11965562034400n,Klo=5226250000000n,Khi=5226252000000n;
const rlo=1414213500000n,rhi=1414213600000n;if(rlo*rlo>=2n*S*S||rhi*rhi<=2n*S*S||Klo*Klo>=16n*S*S+8n*rlo*S||Khi*Khi<=16n*S*S+8n*rhi*S)throw Error('K');
const masks=[];const degree={};let hops=0,seam=0;for(let m=0;m<256;m++){let k=0;for(let i=0;i<8;i++)k+=m>>i&1;if(k!==4)continue;masks.push(m);let d=0;for(let i=0;i<8;i++)for(const dx of [-1,1]){let j=(i+dx+8)%8;if(!(m>>i&1)||(m>>j&1))continue;let z=0;for(let k=Math.min(i,j)+1;k<Math.max(i,j);k++)z+=m>>k&1;let w=Math.abs(i-j)===7;if(w)seam++;if((z+(w?1:0))%2)throw Error('CAR');hops++;d++;}degree[m]=d}
if(degree[85]!==8||degree[170]!==8)throw Error('alt');
let R=10n**40n,term=R,expLower=term;for(let j=1;j<=64;j++){term=term*9n/(2n*BigInt(j));expLower+=term;}
const diag=(-9n*S-E),dlo=m=>BigInt(m+1)*S-9n*S-Khi-E,dhi=m=>BigInt(m+1)*S-9n*S-Klo-E;
if(dlo(2)<=0n||dhi(1)>=0n)throw Error('rank');
const pilots=[];for(const [M,num,den] of [[2,125n,8n],[3,493n,16n]]){let tailLower=R-(num*R*R+den*expLower-1n)/(den*expLower);let deficit=8n*tailLower*S*S-diag*dhi(M)*R;if(deficit<=0n)throw Error('no failure');pilots.push({M,tailLower,diag,dhi:dhi(M),dlo:dlo(M),deficit,negativeMarginFloor:deficit/(R*dhi(M))})}
const inv=Array(17).fill(0n),tot=Array(17).fill(0n);for(const sign of [-1,1])for(let shift=0;shift<8;shift++){const p=Array.from({length:8},(_,i)=>(sign*i+shift+8)%8),seen=new Set(),cy=[];for(let i=0;i<8;i++)if(!seen.has(i)){let j=i,k=0;do{seen.add(j);k++;j=p[j]}while(j!==i);cy.push(k)}let f=0;for(const m of masks){let q=0;for(let i=0;i<8;i++)q|=(m>>i&1)<<p[i];if(m===q)f++}let v=Array(17).fill(0n);v[0]=1n;for(const c of cy)for(let i=c;i<=16;i++)v[i]+=v[i-c];for(let r=0;r<=16;r++){inv[r]+=BigInt(f)*v[r];tot[r]+=BigInt(f)*(v[r]-(r?v[r-1]:0n))}}
function C(n,k){let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n-i+1)/BigInt(i);return a}let curr=0n,currRel=0n,rows=[];for(let m=0;m<=16;m++){if(inv[m]%16n||tot[m]%16n)throw Error('char');curr+=inv[m]/16n;currRel+=tot[m]/16n;rows.push({M:m,localExpanded:70n*C(m+8,8),localInv:curr,relativeExpanded:70n*C(m+7,7),relativeInv:currRel,relativeDenseLower:currRel*(currRel+1n)/2n,dlo:dlo(m),dhi:dhi(m)})}
return JSON.parse(JSON.stringify({masks:masks.length,hops,seam,Klo,Khi,E,R,expLower,pilots,rows},(_,x)=>typeof x==='bigint'?x.toString():x));}
if(typeof module!=='undefined')console.log(JSON.stringify(audit(),null,2));

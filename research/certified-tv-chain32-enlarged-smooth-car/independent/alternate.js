function audit(saved,src,ledger){
const assert=(x,m)=>{if(!x)throw Error(m||'check')},pop=x=>{let n=0;while(x){n++;x&=x-1}return n},sign=(x,j)=>pop(x&((1<<j)-1))%2?-1:1;
const W14=[1,4,8,13,17,20,21,20,17,13,8,4,1],W16=[1,4,9,15,21,26,29,30,29,26,21,15,9,4,1];
for(const [i,s]of src.entries()){let r=JSON.parse(s.raw);assert(s.pin===s.live&&s.pin===s.expected&&r.model==='tV'&&r.n_sites===32&&r.boundary==='P'&&r.lattice==='chain'&&r.params.Nf===16&&r.params.V===[1,2,4][i]);}
function construct(w,V){const M=w.length+1,D=1<<M,S=w.reduce((a,b)=>a+b,0),states=Array.from({length:M+1},()=>[]),d=new Int32Array(D),ptr=new Int32Array(D+1),adj=[],weights=[];
let cov=Array(32).fill(0);for(let l=0;l<32;l++)for(let j=0;j<w.length;j++)cov[(l+j)%32]+=w[j];assert(cov.every(x=>x===S));
for(let x=0;x<D;x++){states[pop(x)].push(x);ptr[x]=adj.length;
for(let j=M-2;j>=0;j--){let n=(x>>j)&1,k=(x>>(j+1))&1;d[x]+=V*w[j]*(2*n-1)*(2*k-1);
 if(n===k)continue;let from=n?j:j+1,to=n?j+1:j,y=x^(1<<from),z=y^(1<<to);
 assert(sign(x,from)*sign(y,to)===1);adj.push(z);weights.push(4*w[j]);}}
ptr[D]=adj.length;for(let x=0;x<D;x++){assert(d[x]===d[(D-1)^x]);for(let j=ptr[x];j<ptr[x+1];j++){let y=adj[j],xc=(D-1)^x,yc=(D-1)^y;let found=false;for(let k=ptr[xc];k<ptr[xc+1];k++)if(adj[k]===yc&&weights[k]===weights[j])found=true;assert(found);}}
return {M,D,S,states,d,ptr,adj:Int32Array.from(adj),weights:Int32Array.from(weights)}}
function run(c,V,iterations,scales){let {M,D,S,states,d,ptr,adj,weights}=c,sets=scales.map(x=>({scale:x,rows:[]}));for(let p=0;p<=M/2;p++){let g=states[p],u=new Float64Array(D),v=new Float64Array(D);for(let x of g)u[x]=1;let shift=(V+4)*S;
for(let t=0;t<iterations;t++){let mx=0;for(let x of g){let sum=(shift-d[x])*u[x];for(let j=ptr[x];j<ptr[x+1];j++)sum+=weights[j]*u[adj[j]];v[x]=sum;if(sum>mx)mx=sum}for(let x of g)v[x]/=mx;[u,v]=[v,u];}
for(let st of sets){let q=Array(D),min=null,lo=null;for(let x of g){let a=Math.max(1,Math.round(u[x]*st.scale));assert(Number.isInteger(a)&&a>0);q[x]=BigInt(a)}for(let x of g){let a=BigInt(d[x])*q[x];for(let j=ptr[x];j<ptr[x+1];j++)a-=BigInt(weights[j])*q[adj[j]];if(min===null||a*lo<min*q[x]){min=a;lo=q[x]}}st.rows.push({p,count:g.length,n:String(min),d:String(lo)})}}
return sets.map(st=>{let best=st.rows.reduce((a,b)=>BigInt(a.n)*BigInt(b.d)<BigInt(b.n)*BigInt(a.d)?a:b);return {M,V,iterations,scale:st.scale,rows:st.rows,n:String(BigInt(best.n)+BigInt(V*S)*BigInt(best.d)),d:String(4n*BigInt(S)*BigInt(best.d)),p:best.p}})}
let out=[];for(let V of [1,2,4]){let c=construct(W14,V);out.push(...run(c,V,1200,V===4?[1e12,1e30]:[1e12]));if(V===4)out.push(...run(c,V,1500,[1e30]))}out.push(...run(construct(W16,4),4,1800,[1e30]));
const ge=(r,n,d)=>BigInt(r.n)*BigInt(d)>=BigInt(r.d)*BigInt(n),lt=(r,n,d)=>!ge(r,n,d);
for(let i=0;i<out.length;i++){let r=out[i],s=saved[i];assert(r.M===s.N&&r.V===s.V&&r.iterations===s.iters&&r.rows.every((x,j)=>x.count===s.rows[j].n));}
for(let [i,n,old]of [[0,-507143,-509753],[1,-395008,-398149],[5,-239068,-244374]]){assert(ge(out[i],n,1000000)&&n>old);assert(ge(saved[i],n,1000000));let line=ledger.lines.find(x=>x.startsWith('tV/chain_32_P_16_'+out[i].V+','));assert(line.split(',')[3]===String(old/1e6));}
assert(lt(out[2],-398149,1000000)&&lt(out[2],-244374,1000000)&&ge(out[3],-241085,1000000)&&ge(out[4],-241084,1000000));
for(let i=0;i<out.length;i++){let r=out[i],s=saved[i];assert(BigInt(r.n)*BigInt(s.d)===BigInt(r.d)*BigInt(s.n));for(let j=0;j<r.rows.length;j++){let a=r.rows[j],b=s.rows[j];assert(BigInt(a.n)*BigInt(b.denominator)===BigInt(a.d)*BigInt(b.numerator),'sector ratio exact equality');}}
return out;
}
if(typeof require!=='undefined'&&require.main===module){const fs=require('fs');console.log(JSON.stringify(audit(...process.argv.slice(2).map(p=>JSON.parse(fs.readFileSync(p,'utf8')))),null,2))}

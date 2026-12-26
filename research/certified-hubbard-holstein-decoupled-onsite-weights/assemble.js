function assemble(src,witnesses,verifyWitness){
const expected=["2,0,1","2,1,1","3,0,1","3,0,2","3,1,1","3,1,2"];if(witnesses.map(t=>[t.k,t.u,t.d].join(",")).sort().join(";")!==expected.sort().join(";"))throw Error("sector census");
let local=witnesses.map(t=>verifyWitness(t,t.k===3?-62:-40));if(local.some(x=>x.bad||BigInt(x.min)<=0n))throw Error("row positivity");
const g=(a,b)=>b?g(b,a%b):a<0n?-a:a,Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);let c=g(a,b);return[a/c,b/c]},P=s=>Q(...s.split("/")),sub=(a,b)=>Q(a[0]*b[1]-b[0]*a[1],a[1]*b[1]),S=a=>a.join("/"),out=[];
for(let rec of src.official.filter(x=>x.ref==="main")){let o=JSON.parse(rec.raw),p=o.params,L=o.n_sites,id=o.instance_id,b=o.boundary;if(id!==rec.id||p.t!==1||p.U!==1||p.w!==5||p.g!==4||p.spinless!==false||p.N_up!==L/2||p.N_dn!==L/2||!["A","O"].includes(b)||!(L===32||L===504))throw Error("source");
if(!src.official.some(x=>x.ref!=="main"&&x.id===rec.id&&x.sha===rec.sha&&x.raw===rec.raw))throw Error("pin");let sites=Array.from({length:L},()=>[0n,0n,0n,0]),bonds=new Map,counts=[0,0,0,0],W=[80n,40n,80n],U=[458n,-716n,458n],mu=[-283n,-614n,-283n];
for(let s=b==="A"?0:-2;s<L;s++){let l=[];for(let j=0;j<3;j++){let i=b==="A"?(s+j)%L:s+j;if(i>=0&&i<L){l.push(i);sites[i][0]+=W[j];sites[i][1]+=U[j];sites[i][2]+=mu[j];sites[i][3]++}}counts[l.length]++;for(let j=1;j<l.length;j++){let k=l[j-1]+","+l[j];bonds.set(k,(bonds.get(k)||0)+1)}}
if(sites.some(x=>x[0]!==200n||x[1]!==200n||x[2]!==-1180n||x[3]!==3)||bonds.size!==(b==="A"?L:L-1)||[...bonds.values()].some(x=>x!==2))throw Error("cover");
let total=Q(-1180n*BigInt(L)-62n*BigInt(counts[3])-40n*BigInt(counts[2]),200n),site=Q(total[0],total[1]*BigInt(L)),old=P(src.prior.find(x=>x.startsWith(id+",")).split(",")[1]),gain=sub(site,old);
if(gain[0]<=0n)throw Error("gain");out.push({id,L,b,counts,onsite:[200,200,-1180],edges:bonds.size,prior:S(old),site:S(site),total:S(total),gain:S(gain),numeric:Number(site[0])/Number(site[1]),nominal:o.rows[0].energy/L})}
return {local,out}
}
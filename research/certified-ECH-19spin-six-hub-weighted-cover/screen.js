
function tree6Setup(){
 let n=19,edges=[[0,6,0],[0,7,0],[0,8,1],[1,6,2],[1,9,2],[2,7,2],[2,10,2],[1,11,3],[2,12,3],[3,8,4],[3,13,5],[3,14,5],[4,9,6],[5,10,6],[4,15,7],[4,16,7],[5,17,7],[5,18,7]],gens=[],pairs=[[1,2],[4,5],[6,7],[9,10],[11,12],[15,17],[16,18]],p=Array.from({length:n},(_,i)=>i);for(let[a,b]of pairs)[p[a],p[b]]=[p[b],p[a]];gens.push(p);for(let[a,b]of [[13,14],[15,16],[17,18]]){let p=Array.from({length:n},(_,i)=>i);[p[a],p[b]]=[p[b],p[a]];gens.push(p)}
 let pop=x=>{let z=0;for(;x;x&=x-1)z++;return z},words=[],ix=new Int32Array(1<<n).fill(-1),reps=[],mult=[];for(let m=0;m<1<<n;m++)if(pop(m)===9){words.push(m);if(ix[m]>=0)continue;let i=reps.length,Q=[m];ix[m]=i;for(let j=0;j<Q.length;j++)for(let p of gens){let x=0;for(let k=0;k<n;k++)if(Q[j]>>k&1)x|=1<<p[k];if(ix[x]<0){ix[x]=i;Q.push(x)}else if(ix[x]!==i)throw Error("orbit")}reps.push(m);mult.push(Q.length)}
 let rows=reps.map(m=>{let d=Array(8).fill(0),off=[];for(let[a,b,t]of edges){let opp=((m>>a)^(m>>b))&1;d[t]+=opp?-1:1;if(opp)off.push([ix[m^(1<<a)^(1<<b)],t])}return{d,off}});return{n,edges,gens,reps,mult,rows,words,ix,count:[2,1,4,2,1,2,2,4]}
}
function run6(g,w,it=160,seed){
 let n=g.reps.length,v=seed?Float64Array.from(seed):new Float64Array(n).fill(1),z=new Float64Array(n),diag=g.rows.map(r=>r.d.reduce((t,x,i)=>t+x*w[i],0)),off=g.rows.map(r=>r.off.map(([k,t])=>[k,2*w[t]])),shift=g.edges.reduce((s,e)=>s+w[e[2]],0);
 for(let j=0;j<it;j++){let mx=0;for(let i=0;i<n;i++){let a=(shift-diag[i])*v[i];for(let[k,u]of off[i])a+=u*v[k];z[i]=a;mx=Math.max(mx,a)}for(let i=0;i<n;i++)z[i]/=mx;[v,z]=[z,v]}
 let norm=0,E=0,grad=Array(w.length).fill(0),lo=Infinity;for(let i=0;i<n;i++){let p=v[i]*g.mult[i];norm+=p*v[i];let h=diag[i]*v[i],d=g.rows[i].d;for(let t=0;t<d.length;t++)grad[t]+=p*v[i]*d[t];for(let[k,t]of g.rows[i].off){grad[t]-=2*p*v[k];h-=2*w[t]*v[k]}lo=Math.min(lo,h/v[i])}
 let site=grad.reduce((s,x,t)=>s+x*w[t],0)/norm/60;return{w:w.slice(),site,lo:lo/60,grad:grad.map((x,t)=>x/norm/g.count[t]),v:Array.from(v)}
}
function norm6(g,w){let z=w.reduce((s,x,i)=>s+x*g.count[i],0);return w.map(x=>18*x/z)}
function screen6(){let g=tree6Setup(),rows=[],best=null,tryW=(w,it,seed,name)=>{let r=run6(g,norm6(g,w),it,seed);rows.push({name,w:r.w,site:r.site,lo:r.lo,grad:r.grad});if(!best||r.site>best.site)best=r;notify(rows[rows.length-1]);return r};tryW(Array(8).fill(1),240,null,"uniform");tryW([1758,1758,1393,983,939,539,885,519],240,null,"transferred");let cur=best,step=.25;
 for(let i=0;i<10;i++){let mean=cur.grad.reduce((s,x,i)=>s+x*g.count[i],0)/18,w=cur.w.map((x,j)=>Math.max(.08,x+step*(cur.grad[j]-mean))),r=tryW(w,160,cur.v,"gradient"+i);if(r.site>=cur.site-1e-10){cur=r;step=Math.min(.5,step*1.12)}else step*=.5}
 let refined=tryW(best.w,500,best.v,"refined");return {rows,dim:g.words.length,orbits:g.reps.length,best:{w:refined.w,site:refined.site,lo:refined.lo,v:refined.v},edges:g.edges,count:g.count,gens:g.gens}
}

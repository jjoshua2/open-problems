function group(b,q,bint=b){
let R=2,L=5,edges=[[0,1],[0,2],[0,3],[0,4],[1,5],[1,6]],max=0,worst=null,all=[];
for(let lm=0;lm<32;lm++){
let leaves=[];for(let i=0;i<5;i++)if(lm>>i&1)leaves.push(i+2);let n=1<<leaves.length,B=new Float64Array(n*n);
for(let rm=0;rm<4;rm++){
let roots=[];for(let j=0;j<2;j++)if(rm>>j&1)roots.push(j);let sites=[...roots,...leaves],k=roots.length,dim=1<<sites.length,nr=1<<k,ed=edges.filter(([i,j])=>sites.includes(i)&&sites.includes(j)).map(([i,j])=>[sites.indexOf(i),sites.indexOf(j)]);let C=new Float64Array(dim*dim),D=new Float64Array(dim*dim),Z=new Float64Array(dim*dim);for(let i=0;i<dim;i++)C[i*dim+i]=Z[i*dim+i]=1;
for(let p=1;p<=35;p++){D.fill(0);for(let s=0;s<dim;s++)for(let [i,j]of ed)if(((s>>i)^(s>>j))&1){let t=s^(1<<i)^(1<<j),w=((i===sites.indexOf(0)&&j===sites.indexOf(1))?bint:b)/p;for(let c=0;c<dim;c++)D[t*dim+c]+=w*C[s*dim+c]}for(let i=0;i<Z.length;i++)Z[i]+=D[i];[C,D]=[D,C]}
let w=2**(2-k)*q**(k-2*leaves.length/5);for(let i=0;i<n;i++)for(let j=0;j<n;j++)for(let r=0;r<nr;r++)B[i*n+j]+=w*Z[(i*nr+r)*dim+j*nr+r];
}
let v=new Float64Array(n).fill(1/Math.sqrt(n)),z=new Float64Array(n);let val=0;for(let t=0;t<50;t++){let norm=0;for(let i=0;i<n;i++){let a=0;for(let j=0;j<n;j++)a+=B[i*n+j]*v[j];z[i]=a;norm+=a*a}norm=Math.sqrt(norm);for(let i=0;i<n;i++)v[i]=z[i]/norm;val=norm}let ub=0;for(let i=0;i<n;i++){let a=0;for(let j=0;j<n;j++)a+=B[i*n+j]*v[j];ub=Math.max(ub,a/v[i])}all.push({lm,ub,val,v:Array.from(v,x=>Math.max(1,Math.round(x*1e8)))});if(ub>max){max=ub;worst=lm}
}
return {A:Math.log(max)/2,max,worst,all};}

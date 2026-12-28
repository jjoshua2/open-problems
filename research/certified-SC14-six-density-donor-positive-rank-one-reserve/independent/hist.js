function hist(R){
let ks=[[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1]],sq=(a,b,c)=>a*a+b*b+c*c,op=new Map,same=new Map,nop=0,ns=0,add=(m,k)=>m.set(k,(m.get(k)||0)+1);
for(let i=0;i<7;i++)for(let j=0;j<7;j++){let p=ks[i],q=ks[j],k0=12-sq(...p)-sq(...q);for(let x=-R;x<=R;x++)for(let y=-R;y<=R;y++)for(let z=-R;z<=R;z++){let d=sq(x,y,z);if(!d)continue;let a=[p[0]-x,p[1]-y,p[2]-z],b=[q[0]+x,q[1]+y,q[2]+z],A=sq(...a),B=sq(...b);if(A<=1||B<=1)continue;let K=k0+A+B;if(K<14||K%2)throw Error('K');add(op,K+','+d);nop++;
if(i<j&&a.some((v,k)=>v!==b[k])){let e=sq(b[0]-p[0],b[1]-p[1],b[2]-p[2]);add(same,K+','+Math.min(d,e)+','+Math.max(d,e));ns+=2}}}
let sort=map=>[...map].map(([k,v])=>[...k.split(',').map(Number),v]).sort((a,b)=>{for(let i=0;i<a.length;i++)if(a[i]!==b[i])return a[i]-b[i];return 0});return{R,nop,ns,op:sort(op),same:sort(same)}
}
function controls(){
let q=Array(16).fill(0n);q[9]=2n;q[6]=2n;for(let m of [3,5,10,12])q[m]=-1n;let norm=q.reduce((a,b)=>a+b*b,0n),sq=[[0,1],[0,2],[1,3],[2,3]],diag=[[0,3],[1,2]],assert=(x,m)=>{if(!x)throw Error(m)};
for(let m=0;m<16;m++){let z=0n;for(let [a,b]of sq){let diff=((m>>a)^(m>>b))&1;z+=(diff?-1n:1n)*q[m]+(diff?2n*q[m^(1<<a)^(1<<b)]:0n)}assert(z===-8n*q[m],'ground');let sp=0n;for(let a=0;a<4;a++)if(m>>a&1)sp+=q[m^(1<<a)];assert(sp===0n,'singlet')}
let v=[[1,0,0,1],[0,1,1,0],[1,0,0,-1],[0,1,-1,0]],C=v.map(a=>v.map(b=>String(q.reduce((s,u,m)=>s+u*u*BigInt(a.reduce((r,c,i)=>r+c*(m>>i&1?1:-1),0)*b.reduce((r,c,i)=>r+c*(m>>i&1?1:-1),0)),0n))));assert(JSON.stringify(C)===JSON.stringify([['32','-32','0','0'],['-32','32','0','0'],['0','0','16','0'],['0','0','0','16']]),'covariance');
let out=[];for(let L of [4,6,8]){let tile=(x,y)=>[x>>1,y>>1],t=(x,y)=>2*(x%2)+(y%2),wrap=x=>(x+L)%L,all=new Set,inside={},outside={},d={};function add(x,y,X,Y,A){X=wrap(X);Y=wrap(Y);let key=[x*L+y,X*L+Y].sort((a,b)=>a-b).join();assert(!all.has(key),'duplicate');all.add(key);let k=[t(x,y),t(X,Y)].sort().join();A[k]=(A[k]||0)+1;}
for(let x=0;x<L;x++)for(let y=0;y<L;y++){for(let [dx,dy]of [[1,0],[0,1]]){let X=wrap(x+dx),Y=wrap(y+dy);add(x,y,X,Y,tile(x,y).join()===tile(X,Y).join()?inside:outside)}
if(x%2===0&&y%2===1)add(x,y,x+1,y+1,d);if(x%2===1&&y%2===0)add(wrap(x+1),y,x,y+1,d)}
let n=L*L/4,check=(o,p)=>assert(Object.keys(o).length===p.length&&p.every(k=>o[k.join()]===n),'cover');check(inside,sq);check(outside,sq);check(d,diag);out.push({L,inside,outside,dimer:d,total:all.size})}
return{norm:String(norm),covNumer:C,covDen:String(4n*norm),torus:out};
}
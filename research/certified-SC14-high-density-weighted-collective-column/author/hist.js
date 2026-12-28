function hist(R){
let ks=[[0,0,0]];for(let j=0;j<3;j++)for(let d of [-1,1]){let a=[0,0,0];a[j]=d;ks.push(a)}
const norm=a=>a.reduce((s,x)=>s+x*x,0),dist=(a,b)=>norm(a.map((x,j)=>x-b[j])),O=new Map,S=new Map;let nop=0,ns=0,univ=new Map;
for(let x=-R;x<=R;x++)for(let y=-R;y<=R;y++)for(let z=-R;z<=R;z++){let q=[x,y,z],d=norm(q);if(!d)continue;univ.set(d,(univ.get(d)??0)+1);for(let i=0;i<7;i++)for(let j=0;j<7;j++){let a=ks[i],b=ks[j],p=a.map((t,k)=>t+q[k]),r=b.map((t,k)=>t-q[k]);if(norm(p)<=1||norm(r)<=1)continue;let k=12+norm(p)+norm(r)-norm(a)-norm(b),ok=k+","+d;if(k<14||k%2)throw Error("K");O.set(ok,(O.get(ok)??0)+1);nop++;if(i<j&&dist(p,r)>0){let e=dist(r,a),lo=Math.min(d,e),hi=Math.max(d,e),sk=k+","+lo+","+hi;S.set(sk,(S.get(sk)??0)+1);ns+=2}}}
const sort=m=>[...m].map(([k,n])=>[...String(k).split(",").map(Number),n]).sort((a,b)=>{for(let i=0;i<a.length;i++){if(a[i]!==b[i])return a[i]-b[i]}return 0});
return{R,nop,ns,op:sort(O),same:sort(S),univ:sort(univ)}
}return hist;
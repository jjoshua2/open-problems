function checkBonds(){
 const loc=(x,y)=>(x+8)%4+4*((y+8)%4),orient=[[1,0],[0,1],[1,1],[1,-1]],edges=new Map;
 for(let y=0;y<4;y++)for(let x=0;x<4;x++)for(let t=0;t<4;t++){
  let a=loc(x,y),b=loc(x+orient[t][0],y+orient[t][1]),k=[Math.min(a,b),Math.max(a,b)].join();
  if(edges.has(k))throw Error("duplicate");edges.set(k,{a,b,t});
 }
 const transforms=[(x,y)=>[x+1,y],(x,y)=>[x,y+1],(x,y)=>[-x,y],(x,y)=>[x,-y],(x,y)=>[y,x]];
 let checked=0;for(let [i,tr]of transforms.entries())for(let z of edges.values()){
  let a=loc(...tr(z.a%4,z.a>>2)),b=loc(...tr(z.b%4,z.b>>2)),k=[Math.min(a,b),Math.max(a,b)].join(),v=edges.get(k);
  if(!v||(v.t<2)!==(z.t<2))throw Error("range");
  let expect=z.t<2?(i===4?-1:1):((i===2||i===3)?-1:1);
  if((v.t%2===z.t%2?1:-1)!==expect)throw Error("sign");checked++;
 }return {edges:edges.size,checked}
}
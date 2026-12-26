function embeddings(){
 const out=[];
 for(let L of [8,10])for(let [a,b]of [[3,3],[4,3]]){
  let checks=0,siteChecks=0,edgeChecks=0,wrapChecks=0;const wrap=(x,n)=>(x%n+n)%n;
  for(let swap of [false,true]){
   let w=swap?b:a,h=swap?a:b;
   for(let y=0;y<=L-h;y++)for(let x=0;x<=L-w;x++)for(let sx of [-1,1])for(let sy of [-1,1]){
    let mp=(i,j)=>[wrap(sx*(swap?j:i),a),wrap(sy*(swap?i:j),b)],ids=new Set;
    for(let j=0;j<h;j++)for(let i=0;i<w;i++){let p=mp(i,j),s=p[0]+p[1]*a;if(ids.has(s))throw Error('alias');ids.add(s);siteChecks++;
      for(let [dx,dy]of [[1,0],[0,1]])if(i+dx<w&&j+dy<h){let q=mp(i+dx,j+dy),d=[Math.abs(q[0]-p[0]),Math.abs(q[1]-p[1])];if(!(d[0]===0&&(d[1]===1||d[1]===b-1)||d[1]===0&&(d[0]===1||d[0]===a-1)))throw Error('not nearest');edgeChecks++;if(d[0]+d[1]>1)wrapChecks++;}
    }checks++;
   }
  }
  out.push({L,a,b,checks,siteChecks,edgeChecks,wrapChecks});
 }
 const alias=[0,3].map(x=>x%3);if(alias[0]!==alias[1])throw Error('alias negative control');
 return {out,negative:{physicalDistinct:[0,3],mod3:alias,reason:'noninjective 4-wide embedding forbidden'}};
}
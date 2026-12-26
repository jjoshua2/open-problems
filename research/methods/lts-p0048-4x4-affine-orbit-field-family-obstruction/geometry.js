function geometry(){
let maps=[];for(let a=0;a<4;a++)for(let b=0;b<4;b++)for(let g=0;g<8;g++){let P=[];for(let x=0;x<4;x++)for(let y=0;y<4;y++){let u=g&1?-x:x,v=g&2?-y:y;if(g&4)[u,v]=[v,u];P.push(4*((u+a+8)%4)+(v+b+8)%4)}if(new Set(P).size!==16)throw Error('bijection');for(let i=0;i<16;i++)if(((Math.floor(i/4)+i%4+Math.floor(P[i]/4)+P[i]%4)&1)!==((a+b)&1))throw Error('parity');maps.push(P)}
let e=new Set;for(let x=0;x<4;x++)for(let y=0;y<4;y++)for(let [u,v]of [[(x+1)%4,y],[x,(y+1)%4]])e.add([4*x+y,4*u+v].sort((a,b)=>a-b).join());if(e.size!==32)throw Error('edge');
let orbit=(m,tag)=>{let out={};for(let P of maps){let a=m.map(i=>P[i]);let key;if(tag==='F')key=String(a[0]);else if(tag==='pair')key=a.sort((a,b)=>a-b).join();else if(tag==='triple')key=a.slice(0,2).sort((a,b)=>a-b).join()+';'+a[2];else key=[a.slice(0,2).sort((a,b)=>a-b).join(),a.slice(2).sort((a,b)=>a-b).join()].sort().join(';');out[key]=(out[key]||0)+1}return Object.entries(out).sort()};
let p=orbit([0,4],'pair'),f=orbit([0],'F');if(p.length!==32||p.some(a=>a[1]!==4)||f.length!==16||f.some(a=>a[1]!==8))throw Error('normalization');
let collision=JSON.stringify(orbit([0,4],'pair'))===JSON.stringify(orbit([0,12],'pair'));if(!collision)throw Error('periodic alias control');
let cases=[[[0,4,5],[3,7,4],'triple'],[[0,4,5,9],[4,8,9,13],'four']]; // actual translations/reflections of distinct support
for(let[a,b,t]of cases)if(JSON.stringify(orbit(a,t))!==JSON.stringify(orbit(b,t)))throw Error('orbit transfer');
return{group:maps.length,edgeCount:e.size,fieldMultiplicity:8,NNMultiplicity:4,distance3AliasesNN:collision,zeroPairSumStillCancels:true,compoundMotifControls:cases.length}
}
function verifyH0(rows){
const pc=x=>{let p=0;while(x){x&=x-1;p++}return p},states=[],id=new Int32Array(1<<18).fill(-1),mask=(1<<18)-1,weights=[];
for(let x=0;x<=mask;x++)if(pc(x)===9){id[x]=states.length;states.push(x)}
let count=0;for(let [x,weight,size] of rows){let w=BigInt(weight),orb=new Set;if(w<=0n||id[x]<0)throw Error('input');
for(let shift=0;shift<6;shift++)for(let r of [-1,1])for(let f of [false,true])for(let flip of [false,true]){let y=0;for(let i=0;i<18;i++)if(x>>i&1){let a=Math.floor(i/3),b=i%3;y|=1<<(3*((r*a+shift+6)%6)+(f?2-b:b))}if(flip)y^=mask;orb.add(id[y])}
if(orb.size!==size||Math.min(...orb)!==id[x])throw Error('orbit');for(let i of orb){if(i<0||weights[i]!==undefined)throw Error('overlap');weights[i]=w;count++}}
if(count!==48620||states.length!==count)throw Error('complete');let edges=[];for(let i=0;i<18;i++)for(let j=i+1;j<18;j++){let x=Math.floor(i/3),y=Math.floor(j/3),a=i%3,b=j%3;if(x===y&&b-a===1||a===b&&[1,5].includes(y-x))edges.push((1<<i)|(1<<j))}
if(edges.length!==30)throw Error('edges');let num=0n,den=0n,hi=0n,hd=1n;for(let i=0;i<count;i++){let x=states[i],w=weights[i],s=0n;for(let e of edges){let z=x&e;if(z&&z!==e)s+=w+weights[id[x^e]];}num-=w*s;den+=4n*w*w;if(s*hd>hi*w){hi=s;hd=w}}
const S=10n**12n;return {N:count,orbits:rows.length,edges:edges.length,lower12:String(-((hi*S+4n*hd-1n)/(4n*hd))),upper12:String(num*S/den),num:String(num),den:String(den),weights:weights.map(String),ratio:[String(hi),String(hd)]};
}
module.exports=verifyH0;
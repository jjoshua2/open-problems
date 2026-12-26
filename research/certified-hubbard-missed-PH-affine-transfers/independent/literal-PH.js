function alternatePH(){
const pc=x=>x.toString(2).replaceAll("0","").length;
const action=(mask,i,cre)=>{let occ=(mask>>i)&1;if((cre&&occ)||(!cre&&!occ))return null;return [mask^(1<<i),pc(mask&((1<<i)-1))%2?-1:1]};
const hop=(s,a,b)=>{let z=action(s,b,false);if(!z)return null;let w=action(z[0],a,true);return w?[w[0],w[1]*z[1]]:null};
const map=(s,down)=>{let fill=down?170:255, t=fill,sg=1;for(let i=7;i>=0;i--)if(s&(1<<i)){let site=i>>1,flip=Boolean(fill&(1<<i)),a=action(t,i,!flip);if(!a)throw Error("map");t=a[0];sg*=a[1]*(flip&&site%2?-1:1)}if(t!==(fill^s))throw Error("bit");return[t,sg]};
function H(s,U,ts,AP){let out=new Map,add=(k,v)=>out.set(k,(out.get(k)||0)+v),nUp=0,nDn=0,D=0;for(let i=0;i<4;i++){let a=(s>>(2*i))&3;nUp+=a&1;nDn+=(a>>1)&1;D+=Number(a===3)}add(s,U*D);
for(let spin=0;spin<2;spin++)for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){let d=j-i,w=0;if(d===1||d===3)w=(d===3&&AP)?1:-1;else if(d===2)w=-ts[spin];if(w)for(let [x,y] of [[i,j],[j,i]]){let a=hop(s,2*x+spin,2*y+spin);if(a)add(a[0],w*a[1]);}}return{out,nUp,nDn}}
function test(down,AP,oldTs,newTs){let mismatches=0,max=0;for(let s=0;s<256;s++){let [t,z]=map(s,down),A=new Map,B=H(t,down?-4:4,newTs,AP),shift=down?4*B.nUp:4*(4-B.nUp-B.nDn);for(let [k,w]of H(s,4,oldTs,AP).out){let [h,p]=map(k,down);A.set(h,(A.get(h)||0)+w*p)}B.out.set(t,(B.out.get(t)||0)+shift);let bad=false;for(let k of new Set([...A.keys(),...B.out.keys()])){let v=(A.get(k)||0)-z*(B.out.get(k)||0);if(v){bad=true;max=Math.max(max,Math.abs(v));}}mismatches+=Number(bad)}return{down,AP,oldTs,newTs,columns:256,mismatches,max}}
let checks=[];for(let AP of [false,true]){checks.push(test(false,AP,[2,2],[-2,-2]),test(true,AP,[0,0],[0,0]),test(true,AP,[2,2],[2,-2]),test(true,AP,[2,2],[2,2]),test(true,AP,[2,2],[-2,-2]));}
if(checks.some(x=>JSON.stringify(x.newTs)==="[2,2]"||x.down&&JSON.stringify(x.newTs)==="[-2,-2]"?x.mismatches===0:x.mismatches!==0))throw Error("sign mapping");
return checks;}
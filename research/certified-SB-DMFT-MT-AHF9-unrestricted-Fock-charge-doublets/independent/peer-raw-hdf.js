
function base64(s){s=s.replace(/\s/g,"");let t="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/",r=[];for(let i=0;i<s.length;i+=4){let n=t.indexOf(s[i])<<18|t.indexOf(s[i+1])<<12|(Math.max(0,t.indexOf(s[i+2]))<<6)|Math.max(0,t.indexOf(s[i+3]));r.push(n>>16&255);if(s[i+2]!=="=")r.push(n>>8&255);if(s[i+3]!=="=")r.push(n&255)}return Uint8Array.from(r)}
function inflateZlib(bytes,start,maxout=300000){
 if((bytes[start]&15)!==8||((bytes[start]<<8|bytes[start+1])%31)||bytes[start+1]&32)throw Error('header');let p=(start+2)*8,out=[];
 const read=n=>{let q=0;for(let i=0;i<n;i++){if(p>=bytes.length*8)throw Error('EOF');q|=((bytes[p>>3]>>(p%8))&1)<<i;p++}return q};
 function tree(lengths){let m=new Map,c=Array(16).fill(0),n=Array(16).fill(0),k=0;for(let l of lengths)if(l)c[l]++;for(let i=1;i<16;i++){k=(k+c[i-1])<<1;n[i]=k}for(let j=0;j<lengths.length;j++){let l=lengths[j];if(l)m.set((1<<l)|n[l]++,j)}return m}
 function decode(t){let c=1;for(let i=1;i<=15;i++){c=c*2+read(1);if(t.has(c))return t.get(c)}throw Error('decode')}
 function fixed(){let a=Array(288).fill(8);for(let i=144;i<256;i++)a[i]=9;for(let i=256;i<280;i++)a[i]=7;return[tree(a),tree(Array(32).fill(5))]}
 function dyn(){let n=read(5)+257,d=read(5)+1,c=read(4)+4,ord=[16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15],a=Array(19).fill(0);for(let i=0;i<c;i++)a[ord[i]]=read(3);let t=tree(a),l=[];while(l.length<n+d){let v=decode(t);if(v<16)l.push(v);else{let cnt=v===16?read(2)+3:v===17?read(3)+3:read(7)+11,x=v===16?l[l.length-1]:0;if(x===undefined)throw Error('rep');for(let j=0;j<cnt;j++)l.push(x)}}if(l.length!==n+d)throw Error('long');return[tree(l.slice(0,n)),tree(l.slice(n))]}
 const lens=[3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258],le=[0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,0],dist=[1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577],de=[0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11,12,12,13,13];
 let last=0;while(!last){last=read(1);let type=read(2);if(type===0){p=(p+7)&~7;let l=read(16),r=read(16);if((l^r)!==65535)throw Error('len');for(let j=0;j<l;j++)out.push(read(8));}else{if(type===3)throw Error('type');let [t,d]=type===1?fixed():dyn();while(true){let v=decode(t);if(v===256)break;if(v<256)out.push(v);else{let j=v-257;if(j<0||j>=lens.length)throw Error('len symbol');let l=lens[j]+read(le[j]),k=decode(d);if(k>=dist.length)throw Error('dist');let dd=dist[k]+read(de[k]);if(dd>out.length)throw Error('back');for(let i=0;i<l;i++)out.push(out[out.length-dd]);}if(out.length>maxout)throw Error('large')}}}
 let j=(p+7)>>3,A=1,B=0;for(let x of out){A=(A+x)%65521;B=(B+A)%65521;}let chk=(B*65536+A)>>>0,actual=(bytes[j]*16777216+bytes[j+1]*65536+bytes[j+2]*256+bytes[j+3])>>>0;if(chk!==actual)throw Error('adler');return {end:j+4,out:Uint8Array.from(out)};
}
function scan(s,src){let b=base64(s),streams=[];for(let i=0;i<b.length-2;i++)if(b[i]===120&&(b[i]*256+b[i+1])%31===0){try{let r=inflateZlib(b,i);if(r.out.length)streams.push({start:i,end:r.end,bytes:Array.from(r.out)});}catch(e){}}
 let vals=[src[0],...src[1].flatMap(x=>x.slice(0,2))],hits=[];
 for(let v of vals){if(v===0)continue;let a=new ArrayBuffer(8);new DataView(a).setFloat64(0,v,true);let u=Array.from(new Uint8Array(a));let f=[];for(let x of streams){let z=x.bytes,xs=[{kind:"direct",b:z}];if(z.length%8===0){let n=z.length/8,un=[];for(let i=0;i<n;i++)for(let j=0;j<8;j++)un.push(z[j*n+i]);xs.push({kind:"unshuffle",b:un})}for(let q of xs)for(let i=0;i<=q.b.length-8;i++)if(u.every((x,k)=>q.b[i+k]===x))f.push([x.start,x.end,z.length,q.kind,i]);}hits.push({v,hits:f})}
 return {bytes:b.length,streams:streams.map(x=>({start:x.start,end:x.end,len:x.bytes.length})),hits}
}

function exactRawCheck(s,d) {
 let bytes=base64(s),dv=new DataView(bytes.buffer);
 let Vstarts=[2441,2468,2495,2521,2548,2575,2602,2629,2656,2683,2710,2737,2763,2790,2817,2844,2871,2898];
 let vectors=[];
 for(let i=0;i<18;i++){let start=Vstarts[i],e=d[1][i%9],z=inflateZlib(bytes,start),w=new DataView(z.out.buffer);if(z.out.length!==16||dv.getFloat64(start-8,true)!==e[0]||w.getFloat64(0,true)!==e[1]||w.getFloat64(8,true)!==0)throw Error("raw bath");vectors.push([start-8,start,z.end,e[0],e[1],0]);}
 let impurity=[2966,2985].map(start=>{let z=inflateZlib(bytes,start),w=new DataView(z.out.buffer);if(z.out.length!==16||w.getFloat64(0,true)!==d[0]||w.getFloat64(8,true)!==0)throw Error("raw impurity");return [start,z.end,d[0],0]});
 return {bytes:bytes.length,vectors,impurity};
}

if (typeof require==="function"&&typeof module!=="undefined"&&require.main===module){const fs=require("fs");console.log(JSON.stringify(exactRawCheck(fs.readFileSync(process.argv[2]).toString("base64"),JSON.parse(fs.readFileSync("source.json","utf8")).actual.spins.up),null,2));}

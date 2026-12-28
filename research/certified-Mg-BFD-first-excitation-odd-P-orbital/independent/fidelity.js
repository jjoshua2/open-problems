function fidelity(r){
 const S=10n**36n,ce=(a,b)=>a>=0n?(a+b-1n)/b:a/b,root=x=>{if(!x)return 0n;let n=1n<<BigInt(Math.ceil(x.toString(2).length/2));while(true){let z=(n+x/n)/2n;if(z>=n)return n;n=z}},ru=x=>{let n=root(x);return n*n===x?n:n+1n},a=-458466000000n,b=-257970000000n,c=-240000000000n;
 let u1=BigInt(r.a.u),u2=BigInt(r.b.u),over=ce(BigInt(r.mix)**2n*S,4n*BigInt(r.a.N)*BigInt(r.b.N)),e1=ce((u1-a)*S,b-a),e0=ce((ru(e1*S)+ru(over*S))**2n,S),exist=c*S-(c-a)*e0-u2*S;if(exist<=0n)throw Error("no s2");let high=ce((u2-b)*S+(b-a)*e0,c-b),e2=e0+high,ov=root((S-e1)*(S-e2))-ru(e1*e0),F=ov*ov/(S+over);if(ov<=0n||e2>=S)throw Error("fidelity");
 return JSON.parse(JSON.stringify({scale:S,e1,over,e0,exist,high,e2,ov,F},(_,v)=>typeof v==="bigint"?String(v):v))
}
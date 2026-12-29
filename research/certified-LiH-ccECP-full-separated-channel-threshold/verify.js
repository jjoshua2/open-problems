function receipt(){let P=10n**12n,li=-196853000000n,liu=-196852638265n,H=-500000000000n,hm=-625000000000n,U=-782199269294n,neutral=li+H,neutralU=liu+H,alloc=[];let a=[['L','L',2n*li],['L','H',neutral],['L','E',li],['H','L',neutral],['H','H',hm],['H','E',H],['E','L',li],['E','H',H],['E','E',0n]];for(let [x,y,e]of a)alloc.push({x,y,e:String(e),gap:String(e-U)});
let C=124272969818004n,A=180605426846072n,G=675286789026804n,B=133024777689591n; // all scale1e14
let n=360n*A*B+32n*C*B+32n*G*A,d=A*B;if(n>545n*d)throw Error('error cap');if(a.filter(x=>x[0]+x[1]!=='LH'&&x[0]+x[1]!=='HL').some(x=>x[2]<=neutralU))throw Error('neutral not unique minimum');
let D=1000n,error=15n*P/D+545n*P/(D*D),finite=neutral-error,margin=finite-U;
if(neutral-U<80000000000n||margin<65000000000n)throw Error('gates');
return Object.fromEntries(Object.entries({li,liu,H,hm,U,neutral,neutralU,n,d,error,finite,margin,asymptoticMargin:neutral-U,thresholdUpperMinusFixedTrialU:neutralU-U,alloc:alloc}).map(([k,v])=>[k,typeof v==='bigint'?String(v):v]))}

console.log(JSON.stringify(receipt(),null,2));

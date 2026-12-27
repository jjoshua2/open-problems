
function decodePatchO12(s,man,b,c,o){let chars="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/",lookup=new Map([...chars].map((v,i)=>[v,i])),bytes=[];
for(let i=0;i<s.length;i+=4){let z=lookup.get(s[i])*262144+lookup.get(s[i+1])*4096+(lookup.get(s[i+2])||0)*64+(lookup.get(s[i+3])||0);bytes.push(z>>16&255);if(s[i+2]!=="=")bytes.push(z>>8&255);if(s[i+3]!=="=")bytes.push(z&255)}if(bytes.length!==man.bytes)throw Error("bytes");
let q=new Int32Array(o.er.length*c.K);for(let e=0;e<o.er.length;e++)for(let k=0;k<c.K;k++)q[e*c.K+k]=o.q[o.rel[e]][k]*man.scale;
let prev=-1,n=0,acc=0,pow=1,idx=-1;for(let z of bytes){acc+=(z&127)*pow;if(z&128)pow*=128;else{if(acc<=0||!Number.isSafeInteger(acc))throw Error("delta");if(idx===-1){prev+=acc;if(prev>=q.length)throw Error("range");idx=prev}else{let v=q[idx]+acc;if(v>=2**31)throw Error("q range");q[idx]=v;idx=-1;n++}acc=0;pow=1}}if(n!==man.changes||idx!==-1||pow!==1)throw Error("count");return q}

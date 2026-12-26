const fs=require("fs");
function ck(x,msg){if(!x)throw Error(msg);}
const [r,c,...parts]=process.argv.slice(2);
ck(parts.length===5,"five immutable row groups");
const actual=JSON.parse(fs.readFileSync(r,"utf8")),z=JSON.parse(fs.readFileSync(c,"utf8")),rows=parts.flatMap(p=>JSON.parse(fs.readFileSync(p,"utf8")));
const expected={cert:z.cert,direct:z.direct,rows,diluteHarmonicToTriangularRatioLower:z.diluteHarmonicToTriangularRatioLower};
ck(JSON.stringify(actual)===JSON.stringify(expected),"exact replay mismatch");console.log(JSON.stringify({PASS:true,rows:rows.length,hingeCerts:z.cert.reduce((s,x)=>s+x.cuts.length,0)}));

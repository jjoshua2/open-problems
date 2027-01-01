import {readFileSync} from 'node:fs';
const actual=readFileSync(new URL('./actual.jsonl',import.meta.url),'utf8');
const load=(key)=>{if(key!=='fcc_generic')throw Error('Unexpected input key');return {'actual.jsonl':actual};};
const store=(key,value)=>{if(key!=='fcc_generic_v8'||!value)throw Error('Unexpected output key');};
const text=(value)=>console.log(JSON.stringify(value));
eval(readFileSync(new URL('./independent-v8-exact.js',import.meta.url),'utf8'));

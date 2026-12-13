"use strict";
// Independent integer checks for 05_02. The proof itself does not rely on this finite run.
// Run with a JavaScript engine accepting the common console.log API.
let count=0;
function check(ok,context){if(!ok) throw new Error(JSON.stringify(context));}
for(let d=1; d<=150; d++){
  for(let D=0; D<=4*d+2; D++) for(let m=2-d; m<=3*d+4-D; m++){
    const e=m+D, r=37*d+25+((37*d+25+e+1)%2), C=r+d;
    const I=(r+m-D-1)/2, t=Math.floor((r+2-d)/2), a=Math.max(0,I-t);
    const x=Math.max(0,Math.floor((m-D-d-1)/2)), q=C%2;
    const b0=m+d-1, K=4*(b0+x)+3*d-2, S=3*d+4-e, N=I-1-S-D;
    if(e>=d) check(N>=5*b0-4 && N>=4*b0+4*x-3 && 2*N>=9*b0+S+4*x-9,[d,D,m,"high"]);
    if(e<d) check(I/2-D-(7*d-e)/2>=3*b0 && 2*(r-K)+2>=r+d+3,[d,D,m,"low"]);
    check(r>=K+2*d+3 && x===Math.max(0,a-d+1-q) && (a===0||2*a<=b0-1-D) &&
          Math.ceil(C/2)-a-x>=a-q && 4*(Math.ceil(C/2)-a)+2-C>C/2,[d,D,m,"param"]);
    count++;
  }
}
let matchCount=0;
for(let b0=1; b0<=100; b0++) for(let x=1; x<=30; x++) for(let S=0; S<=20; S++){
  const N=Math.max(5*b0-4,4*b0+4*x-3, Math.ceil((9*b0+S+4*x-9)/2));
  for(let B=0; B<=Math.floor((3*b0+S-1)/2)+2*x-2; B++){
    const b=Math.min(b0+x,Math.max(b0,2*b0+2*x-1-B)), z=x-(b-b0);
    check(N>=3*b+B-2 && (z===0 || B-b>=2*z-1),[b0,x,S,B,"branch"]);
    matchCount++;
  }
}
console.log("d=1..150; integer parameter checks="+count+"; matching-choice checks="+matchCount+"; failures=0.");

// State-vector simulator and number formatting, shared by every page.
// A complex number is [re, im]. A state on n qubits is an array of 2^n of them, with q0 as the leftmost bit.
// An operation is {g:'H',t:0}, {g:'CX',c:0,t:1}, {g:'CCX',c:0,d:1,t:2}, or {m:<2x2 matrix>,t:0}.
const Q=(()=>{
const R2=Math.SQRT1_2;
const G={
I:{n:'Identity',m:[[[1,0],[0,0]],[[0,0],[1,0]]],tex:[['1','0'],['0','1']],d:'Leaves every state unchanged. In real hardware it marks an idle time slot.',a:'|0⟩ → |0⟩, |1⟩ → |1⟩',b:'No rotation.'},
X:{n:'Pauli-X (NOT)',m:[[[0,0],[1,0]],[[1,0],[0,0]]],tex:[['0','1'],['1','0']],d:'The quantum NOT: swaps the amplitudes of |0⟩ and |1⟩. |+⟩ is left unchanged.',a:'|0⟩ → |1⟩, |1⟩ → |0⟩',b:'180° about the x-axis.'},
Y:{n:'Pauli-Y',m:[[[0,0],[0,-1]],[[0,1],[0,0]]],tex:[['0','−i'],['i','0']],d:'Flips the bit and adds a phase of ±i. Y = iXZ.',a:'|0⟩ → i|1⟩, |1⟩ → −i|0⟩',b:'180° about the y-axis.'},
Z:{n:'Pauli-Z (phase flip)',m:[[[1,0],[0,0]],[[0,0],[-1,0]]],tex:[['1','0'],['0','−1']],d:'Negates the |1⟩ amplitude. Probabilities do not change, so a 0/1 measurement cannot see it alone; put it between two H gates and it acts as X.',a:'|0⟩ → |0⟩, |1⟩ → −|1⟩, |+⟩ → |−⟩',b:'180° about the z-axis.'},
H:{n:'Hadamard',m:[[[R2,0],[R2,0]],[[R2,0],[-R2,0]]],tex:[['1','1'],['1','−1']],pre:'1/√2',d:'Turns basis states into equal superpositions and back. H·H = I, HXH = Z, HZH = X.',a:'|0⟩ → (|0⟩+|1⟩)/√2 = |+⟩, |1⟩ → (|0⟩−|1⟩)/√2 = |−⟩',b:'180° about the axis halfway between x and z.'},
S:{n:'Phase (S)',m:[[[1,0],[0,0]],[[0,0],[0,1]]],tex:[['1','0'],['0','i']],d:'A quarter turn of relative phase. S·S = Z.',a:'|0⟩ → |0⟩, |1⟩ → i|1⟩',b:'90° about the z-axis.'},
T:{n:'T (π/8)',m:[[[1,0],[0,0]],[[0,0],[R2,R2]]],tex:[['1','0'],['0','e<sup>iπ/4</sup>']],d:'An eighth turn of relative phase. T·T = S. H, T and CNOT together can approximate any quantum circuit.',a:'|0⟩ → |0⟩, |1⟩ → e<sup>iπ/4</sup>|1⟩',b:'45° about the z-axis.'}};
const mul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]],add=(a,b)=>[a[0]+b[0],a[1]+b[1]];
const bit=(n,i,q)=>(i>>(n-1-q))&1,ket=(n,i)=>'|'+i.toString(2).padStart(n,'0')+'⟩';
// Bit mask of an operation's control qubits; 0 for a single-qubit gate.
const ctrl=(n,o)=>(o.g==='CX'||o.g==='CCX'?1<<(n-1-o.c):0)|(o.g==='CCX'?1<<(n-1-o.d):0);
const zero=n=>Array.from({length:1<<n},(_,i)=>[i?0:1,0]);
function apply(n,s,o){const N=1<<n,tm=1<<(n-1-o.t);
 const cm=ctrl(n,o);if(cm){for(let i=0;i<N;i++)if((i&cm)===cm&&!(i&tm)){const j=i|tm,x=s[i];s[i]=s[j];s[j]=x}return}
 const m=o.m||G[o.g].m;for(let i=0;i<N;i++)if(!(i&tm)){const j=i|tm,a=s[i],b=s[j];s[i]=add(mul(m[0][0],a),mul(m[0][1],b));s[j]=add(mul(m[1][0],a),mul(m[1][1],b))}}
const run=(n,ops)=>{const s=zero(n);for(const o of ops)apply(n,s,o);return s},probs=s=>s.map(a=>a[0]**2+a[1]**2);
function bloch(n,s,q){let c=[0,0],p0=0,p1=0;const tm=1<<(n-1-q);for(let i=0;i<s.length;i++)if(!(i&tm)){const a=s[i],b=s[i|tm];c=add(c,mul([a[0],-a[1]],b));p0+=a[0]**2+a[1]**2;p1+=b[0]**2+b[1]**2}return[2*c[0],2*c[1],p0-p1]}
const KN=[[1,'1'],[R2,'1/√2'],[.5,'1/2'],[R2/2,'1/(2√2)'],[.25,'1/4']];
function fR(v){const a=Math.abs(v);if(a<1e-7)return'0';const sg=v<0?'−':'';for(const[x,s]of KN)if(Math.abs(a-x)<1e-7)return sg+s;return sg+a.toFixed(3)}
function fC([r,i]){const zr=Math.abs(r)<1e-7;if(Math.abs(i)<1e-7)return fR(zr?0:r);const s=fR(Math.abs(i)),im=s==='1'?'i':s.startsWith('1/')?s.replace(/^1\//,'i/'):s+'i';return zr?(i<0?'−':'')+im:fR(r)+(i<0?' − ':' + ')+im}
const mat=(rows,cls='')=>`<div class="mat ${cls}" style="grid-template-columns:repeat(${rows[0].length},auto)">${rows.flat().map(c=>`<span>${c}</span>`).join('')}</div>`;
return{R2,G,mul,add,bit,ket,ctrl,zero,apply,run,probs,bloch,fR,fC,mat};
})();

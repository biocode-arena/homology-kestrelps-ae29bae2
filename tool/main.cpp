// nrpSearch: protein homology search tool
// Pipeline: k-mer seeding (reduced-10 or exact-20 alphabet) with an index built
// on the queries while streaming the database; per-pair diagonal clustering;
// ungapped diagonal-score selection of the best diagonals; banded gapped
// Smith-Waterman (BLOSUM62 affine); bitscore / e-value ranking.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <cmath>
#include <string>
#include <vector>
#include <algorithm>
#include <atomic>
#include <functional>
#include <thread>
#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>

static int aa_code(char cc){
    char c=(cc>='a'&&cc<='z')?(char)(cc-32):cc;
    switch(c){
        case 'A':return 0; case 'R':return 1; case 'N':return 2; case 'D':return 3;
        case 'C':return 4; case 'Q':return 5; case 'E':return 6; case 'G':return 7;
        case 'H':return 8; case 'I':return 9; case 'L':return 10; case 'K':return 11;
        case 'M':return 12; case 'F':return 13; case 'S':return 14; case 'T':return 15;
        case 'W':return 16; case 'Y':return 17; case 'V':return 18; case 'P':return 19;
        default: return 20;
    }
}
static const int BL[20][20]={
{ 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0},
{-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-2,-3,-2,-3},
{-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3},
{-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3},
{ 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1},
{-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2},
{-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2},
{ 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-1},
{-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-1},
{-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3, 1,-1},
{-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2, 1,-1},
{-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1,-1,-1,-3,-1,-1},
{-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1, 1,-1},
{-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-2,-2,-1, 3,-1,-1},
{-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-2, 4, 1,-1,-2,-3,-1},
{ 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2,-1,-1,-2, 1, 5, 0,-2,-2, 0},
{ 0,-2, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-1,-1, 0,11, 2,-3,-2},
{-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 3,-2,-2, 2, 5,-3,-1},
{-2,-2,-2,-3,-2,-1,-2,-3, 2, 1, 1,-1, 1,-1,-3,-2,-3,-3, 4,-1},
{ 0,-3,-3,-3,-1,-2,-2,-1,-1,-1,-1,-1,-1,-1,-1, 0,-2,-1,-1, 4}
};
static const int B50[20][20]={
{ 4,-1,-2,-2,-1,-1,-1,-1,-2,-1,-1,-1,-1,-2,-1, 1, 0,-2,-2, 0},
{-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-2,-2,-2,-2},
{-2, 0, 6, 1,-3, 0, 0,-1, 0,-3,-3, 0,-2,-3,-1, 0, 0,-3,-3,-2},
{-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1,-1,-2,-3,-3,-2},
{-1,-3,-3,-3, 9,-3,-3,-3,-3,-2,-2,-3,-2,-2,-2,-1,-2,-2,-2,-2},
{-1, 1, 0, 0,-3, 6, 2,-2, 1,-2,-2, 1, 0,-3,-1, 0,-1,-2,-2,-2},
{-1, 0, 0, 2,-3, 2, 5,-2, 0,-3,-3, 1,-2,-2, 0,-1,-2,-3,-2,-2},
{-1,-2,-1,-1,-3,-2,-2, 6,-2,-3,-3,-1,-2,-3,-1, 0,-2,-2,-2,-1},
{-2, 0, 0,-1,-3, 1, 0,-2, 8,-3,-3,-1,-1,-2,-1,-1,-2,-2,-2,-1},
{-1,-3,-3,-3,-2,-2,-3,-3,-3, 4, 2,-3, 1, 0,-2,-1,-2,-2, 3,-1},
{-1,-2,-3,-4,-2,-2,-3,-3,-3, 2, 5,-3, 1, 3,-3,-2,-2,-1, 1,-2},
{-1, 2, 0,-1,-3, 1, 1,-1,-1,-3,-3, 5,-1,-3,-1,-1,-2,-2,-2,-1},
{-1,-1,-2,-3,-2, 0,-2,-2,-1, 1, 1,-1, 5, 0,-2,-1,-1,-1, 1,-1},
{-2,-3,-3,-3,-2,-3,-2,-3,-2, 0, 3,-3, 0, 6,-3,-2,-1, 1,-1,-2},
{-1,-2,-1,-1,-2,-1, 0,-1,-1,-2,-3,-1,-2,-3, 4, 1,-2,-1,-1,-1},
{ 1,-1, 0,-1,-1, 0,-1, 0,-1,-1,-2,-1,-1,-2, 1, 5, 0,-1,-1,-1},
{ 0,-2, 0,-2,-2,-1,-2,-2,-2,-2,-2,-2,-1,-1,-2, 0,11, 2,-2,-2},
{-2,-2,-3,-3,-2,-2,-3,-2,-2,-2,-1,-2,-1, 1,-1,-1, 2, 7,-2,-2},
{-2,-2,-3,-3,-2,-2,-2,-2,-2, 3, 1,-2, 1,-1,-1,-1,-2,-2, 4,-1},
{ 0,-2,-2,-2,-2,-2,-2,-1,-1,-1,-2,-1,-1,-2,-1,-1,-2,-2,-1, 4}
};
static const int (*MATP)[20]=BL;
static inline int blosum(int a,int b){ if((unsigned)a>=20u||(unsigned)b>=20u) return 0; return MATP[a][b]; }

// reduced alphabet (original): groups by physicochemical similarity
// 0{A,G} 1{S,T} 2{I,L,V,M} 3{F,W,Y} 4{R,N,D,Q,E,H,K} 5{P} 8{C}
static const int RED10[20]={0,4,4,4,8,4,4,0,4,2,2,4,2,3,1,1,3,3,2,5};

struct SeqSet {
    std::vector<uint64_t> off;
    std::vector<uint32_t> len;
    std::vector<uint8_t> data;
    std::vector<uint64_t> idoff;
    std::string names;
    int n() const { return (int)len.size(); }
    const uint8_t* seq(int i) const { return data.data()+off[i]; }
    int length(int i) const { return (int)len[i]; }
    const char* id(int i) const { return names.c_str()+idoff[i]; }
};

// Streaming database: memory-mapped file + per-record byte offsets, residues are
// decoded on demand into a caller buffer (keeps peak RAM tiny for huge databases).
struct DbStream {
    int fd=-1; const char* base=nullptr; size_t sz=0;
    std::vector<uint64_t> rstart; // byte offset of first residue byte
    std::vector<uint32_t> rspan;  // bytes spanned by the residue block
    std::vector<uint32_t> rlen;   // residue count
    std::vector<uint64_t> idptr;  // byte offset of id in base
    std::vector<uint32_t> idlen;
    uint64_t totalResidues=0;
    int n() const { return (int)rlen.size(); }
    const char* id(int i) const { return base+idptr[i]; }
    int length(int i) const { return (int)rlen[i]; }
    // decode residues of record i into out (sized >= rlen[i]); codes via fn
    template<class FN>
    int decode(int i, uint8_t* out, FN code) const {
        const char* p=base+rstart[i]; uint32_t end=rspan[i]; int c=0;
        for(uint32_t k=0;k<end && c<(int)rlen[i];k++){ char ch=p[k];
            if(ch=='\n'||ch=='\r'||ch==' ') continue; out[c++]=(uint8_t)code(ch); }
        return c;
    }
};
static void load_db(const char* path, DbStream& S){
    S.fd=open(path,O_RDONLY); if(S.fd<0){fprintf(stderr,"cannot open %s\n",path);exit(1);}
    struct stat st; fstat(S.fd,&st); S.sz=st.st_size;
    char* p=(char*)mmap(0,S.sz,PROT_READ,MAP_PRIVATE,S.fd,0);
    if(p==MAP_FAILED){fprintf(stderr,"mmap fail\n");exit(1);}
    S.base=p; size_t sz=S.sz; size_t i=0;
    while(i<sz){
        if(p[i]=='>'){
            size_t rs=i+1; while(rs<sz&&p[rs]!='\n'&&p[rs]!=' '&&p[rs]!='\t'&&p[rs]!='\r') rs++;
            S.idptr.push_back(i+1); S.idlen.push_back((uint32_t)(rs-(i+1)));
            size_t j=rs; while(j<sz&&p[j]!='\n') j++; // skip rest of header line
            size_t body=j+1; if(j>=sz) body=sz;
            // find next '>'
            size_t k=body; while(k<sz && p[k]!='>') k++;
            S.rstart.push_back(body); S.rspan.push_back((uint32_t)(k-body));
            uint32_t cnt=0; for(size_t t=body;t<k;t++){char c=p[t]; if(c!='\n'&&c!='\r'&&c!=' '&&c!='\t') cnt++;}
            S.rlen.push_back(cnt); S.totalResidues+=cnt;
            i=k;
        } else i++;
    }
}

static void load_fasta(const char* path, SeqSet& S){
    int fd=open(path,O_RDONLY); if(fd<0){fprintf(stderr,"cannot open %s\n",path);exit(1);}
    struct stat st; fstat(fd,&st); size_t sz=st.st_size;
    char* p=(char*)mmap(0,sz,PROT_READ,MAP_PRIVATE,fd,0);
    if(p==MAP_FAILED){fprintf(stderr,"mmap fail\n");exit(1);}
    S.data.reserve(sz);
    uint64_t cur=0; bool inseq=false; size_t i=0;
    while(i<sz){
        if(p[i]=='>'){
            if(inseq) S.len.push_back(cur);
            size_t s=++i;
            while(i<sz&&p[i]!='\n'&&p[i]!=' '&&p[i]!='\t'&&p[i]!='\r') i++;
            S.idoff.push_back(S.names.size());
            S.names.append(p+s,i-s); S.names.push_back(0);
            S.off.push_back(S.data.size());
            while(i<sz&&p[i]!='\n') i++;
            inseq=true; cur=0;
        } else {
            char c=p[i];
            if(c!='\n'&&c!='\r'&&c!=' '){ S.data.push_back((uint8_t)aa_code(c)); cur++; }
            i++;
        }
    }
    if(inseq) S.len.push_back(cur);
    munmap(p,sz); close(fd);
}

struct Params {
    int K=6;
    int exact=0;
    int minDiag=1;
    int band=16;
    int diagCap=8;
    int ungGate=12;
    int topDiagAlign=2;
    int bucketCap=1<<30;
    int maxCand=200;    // max queries to attempt to align per db sequence
    int dmin=1;         // min distinct reduced letters in a seed window (low-complexity filter)
    int sbonus=0;       // extra raw score per supporting seed on the aligned diagonal
    double evalue=100;
    int maxHits=4000;
    int go=11, ge=1;
    int threads=8;
};
struct Hit { int d; float bits; double ev; };
static const double LAM=0.31760, KFAC=0.134007, LN2=0.6931471805599453;

// Banded affine-gap local Smith-Waterman. Row/column buffers are supplied by the
// caller (reused across calls). target_clones lets gcc emit an AVX2 build selected
// at load time with a scalar SSE2 baseline, so the binary is safe on any x86-64.
__attribute__((target_clones("avx2","default")))
static int banded_sw(const uint8_t* qs,int H,const uint8_t* ds,int Wd,int center,int W,int go,int ge,
                     std::vector<int>& Hh,std::vector<int>& Eh,std::vector<int>& Fh,
                     std::vector<int>& Hp,std::vector<int>& Ep,std::vector<int>& Fp){
    int cLo=1+center-W; if(cLo<1)cLo=1;
    int cHi=H+center+W; if(cHi>Wd)cHi=Wd;
    if(cLo>cHi) return 0;
    int cw=cHi-cLo+1;
    if((int)Hh.size()<cw+2){Hh.assign(cw+2,0);Eh.assign(cw+2,0);Fh.assign(cw+2,0);Hp.assign(cw+2,0);Ep.assign(cw+2,0);Fp.assign(cw+2,0);}
    const int NEG=-1000000000;
    for(int t=0;t<cw+2;t++){Hh[t]=0;Eh[t]=NEG;Fh[t]=NEG;}
    int best=0;
    for(int i=1;i<=H;i++){
        int ctr=i+center; int lo=ctr-W; if(lo<cLo)lo=cLo; int hi=ctr+W; if(hi>cHi)hi=cHi;
        if(lo<=hi){
            int blo=lo-cLo+1;
            Hp[blo-1]=0; Ep[blo-1]=NEG; Fp[blo-1]=NEG;
            for(int j=lo;j<=hi;j++){
                int p=j-cLo+1;
                int In=Hp[p-1]-go; if(Ep[p-1]-ge>In)In=Ep[p-1]-ge;
                int Dn=Hh[p]-go;  if(Fh[p]-ge>Dn)Dn=Fh[p]-ge;
                int hv=Hh[p-1]+blosum(qs[i-1],ds[j-1]);
                if(In>hv)hv=In; if(Dn>hv)hv=Dn; if(hv<0)hv=0;
                Hp[p]=hv; Ep[p]=In; Fp[p]=Dn;
                if(hv>best)best=hv;
            }
            if(hi+1<=cHi){int p2=hi+1-cLo+1; Hp[p2]=0;Ep[p2]=NEG;Fp[p2]=NEG;}
        }
        std::swap(Hp,Hh);std::swap(Ep,Eh);std::swap(Fp,Fh);
    }
    return best;
}


int main(int argc,char** argv){
    if(argc<5){fprintf(stderr,"usage: %s queries db out threads\n",argv[0]);return 1;}
    Params P;
    P.threads=atoi(argv[4]); if(P.threads<=0)P.threads=1;
    if(auto*e=getenv("NR_MAT")){ MATP = (atoi(e)==50)? B50 : BL; if(atoi(e)==50){P.go=atoi(getenv("NR_GO")?getenv("NR_GO"):"13");} }
    if(auto*e=getenv("NR_THREADS"))P.threads=atoi(e);

    SeqSet Q; load_fasta(argv[1],Q); DbStream D; load_db(argv[2],D);
    int nq=Q.n(), nd=D.n();
    double ndbr = (double)D.totalResidues; // effective database size in residues

    // adaptive defaults by database scale
    if(nd <= 400000){
        P.K=6; P.exact=0; P.minDiag=1; P.band=32; P.topDiagAlign=2; P.ungGate=10; P.diagCap=12; P.maxCand=1<<30; P.evalue=100;
    } else {
        P.K=6; P.exact=1; P.minDiag=1; P.band=16; P.topDiagAlign=2; P.ungGate=16; P.diagCap=8; P.maxCand=64; P.evalue=100;
    }
    if(nd > 12000000){ P.K=6; P.exact=1; P.ungGate=18; P.bucketCap=20000; P.maxCand=40; P.evalue=100; }
    // env overrides
    if(auto*e=getenv("NR_K"))P.K=atoi(e);
    if(auto*e=getenv("NR_EXACT"))P.exact=atoi(e);
    if(auto*e=getenv("NR_MINDIAG"))P.minDiag=atoi(e);
    if(auto*e=getenv("NR_BAND"))P.band=atoi(e);
    if(auto*e=getenv("NR_EVAL"))P.evalue=atof(e);
    if(auto*e=getenv("NR_MAXHITS"))P.maxHits=atoi(e);
    if(auto*e=getenv("NR_UGATE"))P.ungGate=atoi(e);
    if(auto*e=getenv("NR_TDA"))P.topDiagAlign=atoi(e);
    if(auto*e=getenv("NR_DCAP"))P.diagCap=atoi(e);
    if(auto*e=getenv("NR_BCAP"))P.bucketCap=atoi(e);
    if(auto*e=getenv("NR_MC"))P.maxCand=atoi(e);
    if(auto*e=getenv("NR_DMIN"))P.dmin=atoi(e);
    if(auto*e=getenv("NR_SBONUS"))P.sbonus=atoi(e);
    if(auto*e=getenv("NR_GO"))P.go=atoi(e);
    if(auto*e=getenv("NR_GE"))P.ge=atoi(e);

    const int RA = P.exact?20:10;
    auto rcode=[&](int a)->int{ if(a>=20)return -1; return P.exact? a : RED10[a]; };
    fprintf(stderr,"queries=%d db=%d K=%d RA=%d band=%d tda=%d ugate=%d bcap=%d\n",
            nq,nd,P.K,RA,P.band,P.topDiagAlign,P.ungGate,P.bucketCap);

    // ---- build query k-mer index (dense bucket array) ----
    uint64_t nkey=1; int ovf=0; for(int t=0;t<P.K;t++){ nkey*=RA; if(nkey>((uint64_t)1<<32))ovf=1; }
    if(ovf){ fprintf(stderr,"key space too large (K=%d RA=%d)\n",P.K,RA); return 2; }
    std::vector<uint32_t> start((size_t)nkey+1,0);
    uint64_t powK=1; for(int t=1;t<P.K;t++) powK*=RA;
    // count
    // rolling k-mer window generator: for each window of P.K reduced/exact
    // letters with no wildcard and >= P.dmin distinct letters, call fn(key,startpos).
    // vb/hist are caller-provided scratch (thread-local).
    auto foreach_key=[&](const uint8_t* s,int L,std::vector<int8_t>& vb,std::vector<int>& hist,
                         const std::function<void(uint64_t,int)>& fn){
        if(L<P.K) return;
        vb.resize(L); for(int t=0;t<L;t++) vb[t]=(int8_t)rcode(s[t]);
        const bool needD = P.dmin>1;
        int wild=0, distinct=0;
        if(needD){ if((int)hist.size()<RA){ hist.assign(RA,0);} else { std::fill(hist.begin(),hist.begin()+RA,0); } }
        uint64_t c=0;
        for(int t=0;t<P.K;t++){ int rc=vb[t]; c=c*RA+(rc<0?0:rc); if(rc<0){wild++;} else if(needD){if(hist[rc]++==0)distinct++;} }
        for(int i=0;;i++){
            if(wild==0 && (!needD || distinct>=P.dmin)) fn(c,i);
            if(i+P.K>=L) break;
            int ro=vb[i], ri=vb[i+P.K];
            if(ro<0) wild--; else if(needD){ if(--hist[ro]==0) distinct--; }
            if(ri<0) wild++; else if(needD){ if(hist[ri]++==0) distinct++; }
            c=c-(uint64_t)(ro<0?0:ro)*powK; c=c*RA+(ri<0?0:ri);
        }
    };
    std::vector<int8_t> vbuf; std::vector<int> hist0;
    std::function<void(uint64_t,int)> count_fn=[&](uint64_t c,int){ start[c+1]++; };
    for(int qi=0;qi<nq;qi++) foreach_key(Q.seq(qi),Q.length(qi),vbuf,hist0,count_fn);
    for(uint64_t k=0;k<nkey;k++) start[k+1]+=start[k];
    uint64_t totalEntries=start[nkey];
    std::vector<uint64_t> entries(totalEntries);
    std::vector<uint32_t> fill((size_t)nkey,0);
    for(int qi=0;qi<nq;qi++){
        std::function<void(uint64_t,int)> ff=[&](uint64_t c,int i){ entries[start[c]+fill[c]++]=((uint64_t)qi<<32)|(uint32_t)i; };
        foreach_key(Q.seq(qi),Q.length(qi),vbuf,hist0,ff);
    }
    fill.clear(); fill.shrink_to_fit();
    fprintf(stderr,"index entries=%llu nkey=%llu\n",(unsigned long long)totalEntries,(unsigned long long)nkey);

    std::vector<std::vector<std::vector<Hit>>> tres(P.threads);
    for(int t=0;t<P.threads;t++) tres[t].resize(nq);
    std::atomic<long> nseed{0},ncand{0},nalign{0},nhit{0},nskip{0};

    // prune one per-query vector to keep top cap by bits
    auto prune=[&](std::vector<Hit>& vv){
        int cap=P.maxHits+16;
        if((int)vv.size()>cap){
            std::partial_sort(vv.begin(), vv.begin()+cap, vv.end(),
                [](const Hit&a,const Hit&b){return a.bits>b.bits;});
            vv.resize(cap);
        }
    };

    auto worker=[&](int tid){
        std::vector<std::vector<int64_t>> seeds(nq);
        std::vector<int> touched; touched.reserve(512);
        std::vector<int> stamp(nq,0); int curstamp=0;
        std::vector<int> dh, usedD, allD;
        std::vector<int> dmn, dmx;
        std::vector<int> Hh,Eh,Fh,Hp,Ep,Fp;
        std::vector<int8_t> vb; std::vector<int> hst; std::vector<uint8_t> dsbuf;
        for(long di=tid; di<nd; di+=P.threads){
            int dn=D.length(di);
            dsbuf.resize(dn); D.decode(di, dsbuf.data(), aa_code);
            const uint8_t* ds=dsbuf.data();
            curstamp++; touched.clear();
            const bool needD = P.dmin>1;
            if(dn>=P.K){
                vb.resize(dn); for(int t=0;t<dn;t++) vb[t]=(int8_t)rcode(ds[t]);
                int wild=0, distinct=0;
                if(needD){ if((int)hst.size()<RA){hst.assign(RA,0);} else std::fill(hst.begin(),hst.begin()+RA,0); }
                uint64_t c=0;
                for(int t=0;t<P.K;t++){ int rc=vb[t]; c=c*RA+(rc<0?0:rc); if(rc<0)wild++; else if(needD){if(hst[rc]++==0)distinct++;} }
                for(int j=0;;j++){
                    if(wild==0 && (!needD || distinct>=P.dmin)){
                        uint32_t s0=start[c], s1=start[c+1];
                        if((int)(s1-s0)>P.bucketCap){ nskip.fetch_add(1,std::memory_order_relaxed); }
                        else for(uint32_t e=s0;e<s1;e++){
                            uint64_t ent=entries[e]; int qi=(int)(ent>>32); int i=(int)(ent&0xffffffffu);
                            if(stamp[qi]!=curstamp){stamp[qi]=curstamp;touched.push_back(qi);seeds[qi].clear();}
                            seeds[qi].push_back(((int64_t)i<<32)|(uint32_t)j);
                            nseed.fetch_add(1,std::memory_order_relaxed);
                        }
                    }
                    if(j+P.K>=dn) break;
                    int ro=vb[j], ri=vb[j+P.K];
                    if(ro<0) wild--; else if(needD){ if(--hst[ro]==0) distinct--; }
                    if(ri<0) wild++; else if(needD){ if(hst[ri]++==0) distinct++; }
                    c=c-(uint64_t)(ro<0?0:ro)*powK; c=c*RA+(ri<0?0:ri);
                }
            }
            // cap candidates per db seq: keep the top maxCand queries by seed count
            int maxCand = P.maxCand;
            if((int)touched.size() > maxCand){
                std::sort(touched.begin(), touched.end(), [&](int a,int b){return seeds[a].size()>seeds[b].size();});
                touched.resize(maxCand);
            }
            for(int qi: touched){
                auto& sl=seeds[qi]; int qlen=Q.length(qi);
                const uint8_t* qs=Q.seq(qi);
                int doff=qlen, dsz=qlen+dn+2;
                if((int)dh.size()<dsz){ dh.assign(dsz,0); dmn.assign(dsz,0); dmx.assign(dsz,0); }
                usedD.clear(); allD.clear();
                for(int64_t pk: sl){
                    int i=(int)(pk>>32), j=(int)(pk&0xffffffffu); int dg=j-i+doff;
                    if(dh[dg]==0){ usedD.push_back(dg); dmn[dg]=i; dmx[dg]=i; }
                    else { if(i<dmn[dg])dmn[dg]=i; if(i>dmx[dg])dmx[dg]=i; }
                    dh[dg]++; allD.push_back(dg);
                }
                if(usedD.size()>(size_t)P.diagCap)
                    std::sort(usedD.begin(),usedD.end(),[&](int a,int b){return dh[a]>dh[b];});
                struct Diag{int ub;int center;int cnt;};
                std::vector<Diag> dl;
                int ndiag=(int)usedD.size(); if(ndiag>P.diagCap)ndiag=P.diagCap;
                int pad=P.band+P.K+8;
                for(int idx=0;idx<ndiag;idx++){
                    int dg=usedD[idx]; if(dh[dg]<P.minDiag) continue;
                    int center=dg-doff;
                    int lo=dmn[dg]-pad; if(lo<0)lo=0;
                    int hi=dmx[dg]+P.K-1+pad; if(hi>qlen-1)hi=qlen-1;
                    int us=0,ub=0;
                    for(int i=lo;i<=hi;i++){ int j=i+center; if(j<0)continue; if(j>=dn)break; us+=blosum(qs[i],ds[j]); if(us>ub)ub=us; if(us<0)us=0; }
                    dl.push_back({ub,center,dh[dg]});
                }
                for(int dg: allD) dh[dg]=0;
                if(dl.empty()) continue;
                std::sort(dl.begin(),dl.end(),[](const Diag&a,const Diag&b){return a.ub>b.ub;});
                int na=P.topDiagAlign; if(na>(int)dl.size())na=(int)dl.size();
                int pairbest=0; int paircnt=0;
                for(int k=0;k<na;k++){
                    int ub=dl[k].ub; if(ub<P.ungGate) break;
                    int center=dl[k].center;
                    ncand.fetch_add(1,std::memory_order_relaxed);
                    int best=banded_sw(qs,qlen,ds,dn,center,P.band,P.go,P.ge,Hh,Eh,Fh,Hp,Ep,Fp);
                    nalign.fetch_add(1,std::memory_order_relaxed);
                    if(best>pairbest){ pairbest=best; paircnt=dl[k].cnt; }
                }
                if(pairbest>0){
                    int sc = pairbest + P.sbonus*paircnt;
                    double bits=(LAM*sc-log(KFAC))/LN2;
                    double ev=KFAC*(double)qlen*ndbr*exp(-LAM*(double)sc);
                    if(ev<1e-300)ev=0.0;
                    if(ev<=P.evalue){ auto&vq=tres[tid][qi]; vq.push_back({(int)di,(float)bits,ev}); nhit.fetch_add(1,std::memory_order_relaxed);
                        if((int)vq.size() > P.maxHits*2) prune(vq); }
                }
            }
        }
    };
    std::vector<std::thread> ths; for(int t=0;t<P.threads;t++) ths.emplace_back(worker,t); for(auto&t:ths)t.join();
    fprintf(stderr,"seeds=%ld cand=%ld align=%ld hits=%ld skippedBuckets=%ld\n",(long)nseed.load(),(long)ncand.load(),(long)nalign.load(),(long)nhit.load(),(long)nskip.load());

    FILE* out=fopen(argv[3],"w");
    {
        std::vector<Hit> merged;
        for(int qi=0;qi<nq;qi++){
            merged.clear();
            size_t s=0; for(int t=0;t<P.threads;t++) s+=tres[t][qi].size();
            merged.reserve(s);
            for(int t=0;t<P.threads;t++){ for(auto&h:tres[t][qi]) merged.push_back(h); }
            std::sort(merged.begin(),merged.end(),[](const Hit&a,const Hit&b){return a.bits>b.bits;});
            int em=0;
            for(auto&h:merged){
                if(em>=P.maxHits)break;
                fprintf(out,"%s\t%.*s\t%.6g\t%.6g\n",Q.id(qi),(int)D.idlen[h.d],D.id(h.d),h.ev,h.bits);
                em++;
            }
        }
    }
    fclose(out);
    return 0;
}

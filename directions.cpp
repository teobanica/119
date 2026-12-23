// Exact checks of isolation in outer order three. Move the test direction to infinity.
// g++ -std=c++17 -O3 directions.cpp -o directions && ./directions
#include <array>
#include <cassert>
#include <cstdio>
#include <algorithm>
#include <vector>
using namespace std;
using Row=array<int,9>;
int power(int x,int a,int p){
    long long y=1,b=x;
    while(a){if(a&1)y=y*b%p; b=b*b%p;a>>=1;} return int(y);
}
bool prime(int p){
    for(int k=2;k<=p/k;k++)if(p%k==0)return false;
    return p>=2;
}
int root(int q,int p){
    for(int k=2;k<p;k++){int u=power(k,(p-1)/q,p);if(u!=1)return u;}
    return 0;
}
struct Test{
    int p,q;
    array<Row,9> A{};
    vector<vector<int>> delta;
    Test(int P,int Q):p(P),q(Q),delta(q+1,vector<int>(q,3)){
        int w=root(3,p),z=root(q,p);assert(w>1&&z>1);
        for(int i=0;i<9;i++)for(int j=0;j<9;j++)
            A[i][j]=power(w,((i/3-j/3)*(i%3-j%3)+6)%3,p);
        for(int a=0;a<q;a++)for(int b=0;b<q;b++)if(a!=b)
            delta[a][b]=int(3LL*power(z,power(a+q-b,q-2,q),p)%p);
    }
    // Fraction-free row elimination, so only multiplication, subtraction and swaps.
    bool enough(array<int,3>s,array<int,3>t,int r) const{
        auto M=A;
        for(int i=0;i<9;i++)M[i][i]-=delta[s[i/3]][t[i%3]];
        int d=0;
        for(int j=0;j<9;j++){
            int i=d;while(i<9&&M[i][j]==0)++i;
            if(i==9)continue;
            swap(M[i],M[d]);
            for(i=d+1;i<9;i++)for(int k=j+1;k<9;k++)
                M[i][k]=int((1LL*M[d][j]*M[i][k]-1LL*M[i][j]*M[d][k])%p);
            if(++d==r)return true;
        }
        return false;
    }
};
int main(){
    for(int q=5;q<=79;q++)if(prime(q)){
        vector<Test> F;
        for(int p=1+3*q*(1+100000/(3*q));F.size()<5;p+=3*q)
            if(prime(p))F.emplace_back(p,q);
        int h[5]={},tot[2]={};
        // Every permutation of a triple is affine on the outer F_3, acting
        // by a Galois conjugation on the cubic root, fixing the q-th root.
        for(int a=2;a<=q;a++){
            for(int x=2;x<q;x++)if(x!=a)
            for(int y=x+1;y<q;y++)if(y!=a)
            for(int z=y+1;z<q;z++)if(z!=a){
                int on=a==q;
                ++tot[on]; int k=0;
                for(;k<5;k++)if(F[k].enough({0,1,a},{x,y,z},9-on))break;
                if(k==5){printf("unresolved %d: %d %d %d %d\n",q,a,x,y,z);return 1;}
                ++h[k];
            }
        }
        assert(tot[1]==(q-2)*(q-3)*(q-4)/6&&tot[0]==tot[1]*(q-5));
        printf("q=%2d on=%6d off=%8d extra reductions=%d\n",q,tot[1],tot[0],h[1]+h[2]+h[3]+h[4]);
        fflush(stdout);
    }
}

#include <assert.h>
#include <stdio.h>
#include <gmp.h>

static void f(mpz_t out, const mpz_t k, const mpz_t i, const mpz_t m) {
  const int a[4]={-4,-4,8,8}, b[4]={7,-7,1,-1};
  mpz_t n,w;
  mpz_inits(n,w,NULL);
  mpz_mul_ui(n,k,16); mpz_add_ui(n,n,4); mpz_set(out,n);
  for(int j=0;j<4;++j) {
    mpz_set_si(w,a[j]);
    if(b[j]>0) mpz_addmul_ui(w,i,b[j]); else mpz_submul_ui(w,i,-b[j]);
    mpz_powm(w,w,n,m);
    mpz_addmul_ui(out,w,j<2?2:4);
  }
  mpz_mod(out,out,m); mpz_clears(n,w,NULL);
}
int main(void) {
  mpz_t k,i,m,d,md,q,y,z,x,v,h;
  mpz_inits(k,i,m,d,md,q,y,z,x,v,h,NULL);
  mpz_set_ui(i,4);mpz_set_ui(m,17);
  for(unsigned r=0;r<17;++r) {
    mpz_set_ui(k,r);f(y,k,i,m);
    if(!mpz_sgn(y)) break;
  }
  assert(!mpz_sgn(y));
  for(unsigned e=1;e<2100;) {
    unsigned t=2*e<2100?2*e:2100;
    mpz_set(d,m);mpz_ui_pow_ui(m,17,t);
    mpz_mul(y,i,i);mpz_add_ui(y,y,1);mpz_mul_ui(q,i,2);
    assert(mpz_invert(q,q,m));mpz_submul(i,y,q);mpz_mod(i,i,m);
    mpz_mul(y,i,i);mpz_add_ui(y,y,1);assert(mpz_divisible_p(y,m));
    mpz_divexact(md,m,d);
    f(y,k,i,m);mpz_add(h,k,d);f(z,h,i,m);mpz_sub(z,z,y);
    assert(mpz_divisible_p(y,d));assert(mpz_divisible_p(z,d));
    mpz_divexact(y,y,d);mpz_divexact(z,z,d);assert(mpz_invert(z,z,md));
    mpz_mul(x,z,y);mpz_neg(x,x);mpz_mod(x,x,md);mpz_addmul(k,x,d);
    e=t;
  }
  f(y,k,i,m);assert(!mpz_sgn(y));
  mpz_mul_ui(v,k,4);mpz_add_ui(v,v,1);mpz_mod(v,v,m);
  mpz_out_str(stdout,10,k);putchar('\n');
  mpz_clears(k,i,m,d,md,q,y,z,x,v,h,NULL);
}

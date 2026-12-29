/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_orient - exact orientation predicates.
 */

#include <zeo/zeo_orient.h>

/* The orientation predicates return the exact sign of determinants. A determinant is first computed
 * by floating-point arithmetics, and its sign is adopted if its absolute value is larger than the
 * error bound. Otherwise, it is computed exactly by the arithmetics of expansions (provided by ZM),
 * namely, sums of nonoverlapping floating-point numbers. For 3D points, it is computed in about
 * twice the working precision before that, since the exact computation is far more expensive.
 * They are based on a method by Shewchuk:
 *   J. R. Shewchuk, Adaptive Precision Floating-Point Arithmetic and Fast Robust Geometric Predicates,
 *   Discrete & Computational Geometry, 18(3):305-363, 1997.
 * IEEE 754 double precision with round-to-nearest, no extended precision for intermediate values,
 * no fused multiply-add contraction, and neither overflow nor underflow are assumed. */

/* unit roundoff */
#define ZEO_ORIENT_U          ( 0.5 * DBL_EPSILON )
/* error bounds of the floating-point filters (see doc) */
#define ZEO_ORIENT2D_ERRBOUND ( ( 4.0 +  64.0 * ZEO_ORIENT_U ) * ZEO_ORIENT_U )
#define ZEO_ORIENT3D_ERRBOUND ( ( 8.0 + 256.0 * ZEO_ORIENT_U ) * ZEO_ORIENT_U )
/* error bound of the computation in twice the working precision (see doc) */
#define ZEO_ORIENT3D_ERRBOUND2 ( 80.0 * ZEO_ORIENT_U * ZEO_ORIENT_U )

/* maximum sizes of expansions: sums of 6 and 24 triple products, respectively, each of which has
 * at most 4 components. */
#define ZEO_ORIENT2D_EXPANSION_MAX 24
#define ZEO_ORIENT3D_EXPANSION_MAX 96

/* error bound of the floating-point filter for the in-circle predicate by Shewchuk */
#define ZEO_INCIRCLE2D_ERRBOUND  ( ( 10.0 + 96.0 * ZEO_ORIENT_U ) * ZEO_ORIENT_U )
/* error bound of the in-circle predicate in twice the working precision. A term of the determinant
 * passes three multiplications and four additions, the errors of which relative to the sum of the
 * absolute values of terms are less than 8u^2 and 4u^2, respectively. The bound has a margin of
 * three times. */
#define ZEO_INCIRCLE2D_ERRBOUND2 ( 128.0 * ZEO_ORIENT_U * ZEO_ORIENT_U )

/* maximum size of an expansion of the in-circle predicate: sum of four products of a squared norm
 * and an orientation. The latter has at most 12 components, and is scaled four times twice. */
#define ZEO_INCIRCLE2D_EXPANSION_MAX 384

/* expansion of the orientation of three 2D points. */
static int _zOrient2DExpansion(const double a[], const double b[], const double c[], double e[])
{
  int n = 0;

  /* det[ b 1; c 1; a 1 ] expanded along the last column */
  n = zAddExpansionTripleProd( n, e,  c[0], a[1], 1 );
  n = zAddExpansionTripleProd( n, e, -c[1], a[0], 1 );
  n = zAddExpansionTripleProd( n, e, -b[0], a[1], 1 );
  n = zAddExpansionTripleProd( n, e,  b[1], a[0], 1 );
  n = zAddExpansionTripleProd( n, e,  b[0], c[1], 1 );
  n = zAddExpansionTripleProd( n, e, -b[1], c[0], 1 );
  return n;
}

/* exact orientation of three 2D points. */
static int _zOrient2DExact(const double a[], const double b[], const double c[])
{
  double e[ZEO_ORIENT2D_EXPANSION_MAX];
  int n;

  n = _zOrient2DExpansion( a, b, c, e );
  return zSgnExpansion( n, e );
}

/* orientation of three 2D points. */
int zOrient2D(const double a[], const double b[], const double c[])
{
  double l, r, d;

  l = ( b[0] - a[0] ) * ( c[1] - a[1] );
  r = ( b[1] - a[1] ) * ( c[0] - a[0] );
  d = l - r;
  if( fabs( d ) > ZEO_ORIENT2D_ERRBOUND * ( fabs( l ) + fabs( r ) ) )
    return d > 0 ? 1 : -1;
  if( l == 0 && r == 0 ) return 0;
  return _zOrient2DExact( a, b, c );
}

/* add a 3x3 determinant of row vectors to an expansion. */
static int _zAddExpansionDet3(int n, double e[], const double r0[], const double r1[], const double r2[])
{
  n = zAddExpansionTripleProd( n, e,  r0[0], r1[1], r2[2] );
  n = zAddExpansionTripleProd( n, e, -r0[0], r1[2], r2[1] );
  n = zAddExpansionTripleProd( n, e, -r0[1], r1[0], r2[2] );
  n = zAddExpansionTripleProd( n, e,  r0[1], r1[2], r2[0] );
  n = zAddExpansionTripleProd( n, e,  r0[2], r1[0], r2[1] );
  n = zAddExpansionTripleProd( n, e, -r0[2], r1[1], r2[0] );
  return n;
}

/* exact orientation of four 3D points. */
static int _zOrient3DExact(const double a[], const double b[], const double c[], const double d[])
{
  double e[ZEO_ORIENT3D_EXPANSION_MAX];
  int n = 0;

  /* det[ b 1; c 1; d 1; a 1 ] expanded along the last column, where the rows of the minors with
   * negative signs are swapped instead. */
  n = _zAddExpansionDet3( n, e, d, c, a );
  n = _zAddExpansionDet3( n, e, b, d, a );
  n = _zAddExpansionDet3( n, e, c, b, a );
  n = _zAddExpansionDet3( n, e, b, c, d );
  return zSgnExpansion( n, e );
}

/* check if two 3D points coincide with each other. */
#define _zOrient3DIsCoincident(a,b) ( (a)[0] == (b)[0] && (a)[1] == (b)[1] && (a)[2] == (b)[2] )

/* z ( x0 y1 - x1 y0 ) in twice the working precision, the lower part of which is put into lower. */
static double _zOrient3DTerm(double x0, double y1, double x1, double y0, double z, double *lower)
{
  double m0, m1, s, t, e0, e1, es, et;

  m0 = zMul( x0, y1, &e0 );
  m1 = zMul( x1, y0, &e1 );
  s = zAdd( m0, -m1, &es );
  es += e0 - e1;
  t = zMul( s, z, &et );
  *lower = et + es * z;
  return t;
}

/* determinant of row vectors p, q and r by floating-point arithmetics. */
static double _zOrient3DDet(const double p[], const double q[], const double r[])
{
  return r[2] * ( p[0]*q[1] - p[1]*q[0] ) + r[0] * ( p[1]*q[2] - p[2]*q[1] ) + r[1] * ( p[2]*q[0] - p[0]*q[2] );
}

/* orientation of four 3D points that is not determined by the floating-point filter, where p, q and
 * r are the rounded differences of b, c and d from a, respectively, and perm is the sum of the
 * absolute values of the products of their components. */
static int _zOrient3DAdaptive(const double a[], const double b[], const double c[], const double d[], const double p[], const double q[], const double r[], double perm)
{
  double e[ZEO_ORIENT3D_EXPANSION_MAX];
  double pe[3], qe[3], re[3]; /* rounding errors of p, q and r */
  double t0, t1, t2, l0, l1, l2, s, e0, e1, det;
  int i, n;
  bool exact = true;

  if( perm == 0 || _zOrient3DIsCoincident( b, c ) || _zOrient3DIsCoincident( c, d ) || _zOrient3DIsCoincident( d, b ) )
    return 0;
  for( i=0; i<3; i++ ){
    zAdd( b[i], -a[i], &pe[i] );
    zAdd( c[i], -a[i], &qe[i] );
    zAdd( d[i], -a[i], &re[i] );
    if( pe[i] != 0 || qe[i] != 0 || re[i] != 0 ) exact = false;
  }
  t0 = _zOrient3DTerm( p[0], q[1], p[1], q[0], r[2], &l0 );
  t1 = _zOrient3DTerm( p[1], q[2], p[2], q[1], r[0], &l1 );
  t2 = _zOrient3DTerm( p[2], q[0], p[0], q[2], r[1], &l2 );
  s = zAdd( t0, t1, &e0 );
  s = zAdd( s, t2, &e1 );
  det = e0 + e1 + l0 + l1 + l2;
  if( !exact ) /* the first-order terms of the rounding errors of the differences */
    det += _zOrient3DDet( pe, q, r ) + _zOrient3DDet( p, qe, r ) + _zOrient3DDet( p, q, re );
  det += s;
  if( fabs( det ) > ZEO_ORIENT3D_ERRBOUND2 * perm )
    return det > 0 ? 1 : -1;
  if( !exact ) return _zOrient3DExact( a, b, c, d );
  /* the determinant of the differences is exact */
  n = _zAddExpansionDet3( 0, e, p, q, r );
  return zSgnExpansion( n, e );
}

/* orientation of four 3D points. */
int zOrient3D(const double a[], const double b[], const double c[], const double d[])
{
  double p[3], q[3], r[3], pq[6], det, perm;
  int i;

  for( i=0; i<3; i++ ){
    p[i] = b[i] - a[i];
    q[i] = c[i] - a[i];
    r[i] = d[i] - a[i];
  }
  pq[0] = p[0] * q[1]; pq[1] = p[1] * q[0];
  pq[2] = p[1] * q[2]; pq[3] = p[2] * q[1];
  pq[4] = p[2] * q[0]; pq[5] = p[0] * q[2];
  det = r[2] * ( pq[0] - pq[1] ) + r[0] * ( pq[2] - pq[3] ) + r[1] * ( pq[4] - pq[5] );
  perm = fabs( r[2] ) * ( fabs( pq[0] ) + fabs( pq[1] ) )
       + fabs( r[0] ) * ( fabs( pq[2] ) + fabs( pq[3] ) )
       + fabs( r[1] ) * ( fabs( pq[4] ) + fabs( pq[5] ) );
  if( fabs( det ) > ZEO_ORIENT3D_ERRBOUND * perm )
    return det > 0 ? 1 : -1;
  return _zOrient3DAdaptive( a, b, c, d, p, q, r, perm );
}

/* a number in twice the working precision */
typedef struct{
  double h; /* higher part */
  double l; /* lower part */
} _zDouble2;

/* addition in twice the working precision */
static _zDouble2 _zDouble2Add(_zDouble2 a, _zDouble2 b)
{
  _zDouble2 c;
  double s, e;

  s = zAdd( a.h, b.h, &e );
  e += a.l + b.l;
  c.h = zAdd( s, e, &c.l );
  return c;
}

/* multiplication in twice the working precision */
static _zDouble2 _zDouble2Mul(_zDouble2 a, _zDouble2 b)
{
  _zDouble2 c;
  double p, e;

  p = zMul( a.h, b.h, &e );
  e += a.h * b.l + a.l * b.h;
  c.h = zAdd( p, e, &c.l );
  return c;
}

/* a b + s c d in twice the working precision, where s is either 1 or -1. */
static _zDouble2 _zDouble2Prod2(_zDouble2 a, _zDouble2 b, double s, _zDouble2 c, _zDouble2 d)
{
  c.h *= s;
  c.l *= s;
  return _zDouble2Add( _zDouble2Mul( a, b ), _zDouble2Mul( c, d ) );
}

/* add the product of the squared norm of a 2D vector p and an expansion m multiplied by s, which is
 * either 1 or -1, to an expansion. */
static int _zAddExpansionSqrNormProd(int n, double e[], const double p[], double s, int nm, const double m[])
{
  double m1[ZEO_ORIENT2D_EXPANSION_MAX], m2[2*ZEO_ORIENT2D_EXPANSION_MAX];
  int i, j, n1, n2;

  for( i=0; i<2; i++ ){
    n1 = zScaleExpansion( nm, m, p[i], m1 );
    n2 = zScaleExpansion( n1, m1, s * p[i], m2 );
    for( j=0; j<n2; j++ )
      n = zGrowExpansion( n, e, m2[j], e );
  }
  return n;
}

/* exact in-circle test of four 2D points. */
static int _zInCircle2DExact(const double a[], const double b[], const double c[], const double d[])
{
  double e[ZEO_INCIRCLE2D_EXPANSION_MAX], m[ZEO_ORIENT2D_EXPANSION_MAX];
  int n = 0, nm;

  nm = _zOrient2DExpansion( b, c, d, m );
  n = _zAddExpansionSqrNormProd( n, e, a, 1, nm, m );
  nm = _zOrient2DExpansion( a, c, d, m );
  n = _zAddExpansionSqrNormProd( n, e, b,-1, nm, m );
  nm = _zOrient2DExpansion( a, b, d, m );
  n = _zAddExpansionSqrNormProd( n, e, c, 1, nm, m );
  nm = _zOrient2DExpansion( a, b, c, m );
  n = _zAddExpansionSqrNormProd( n, e, d,-1, nm, m );
  return zSgnExpansion( n, e );
}

/* in-circle test of four 2D points that is not determined by the floating-point filter, where perm is
 * the sum of the absolute values of the terms of the determinant. */
static int _zInCircle2DAdaptive(const double a[], const double b[], const double c[], const double d[], double perm)
{
  const double *v[3];
  double e[ZEO_INCIRCLE2D_EXPANSION_MAX], m[ZEO_ORIENT2D_EXPANSION_MAX];
  double p[3][2];
  _zDouble2 q[3][2], det, t;
  int i, j, k, n, nm;
  bool exact = true;

  if( perm == 0 ) return 0;
  v[0] = a; v[1] = b; v[2] = c;
  for( i=0; i<3; i++ )
    for( j=0; j<2; j++ ){
      p[i][j] = q[i][j].h = zAdd( v[i][j], -d[j], &q[i][j].l );
      if( q[i][j].l != 0 ) exact = false;
    }
  det.h = det.l = 0;
  for( i=0; i<3; i++ ){
    j = ( i + 1 ) % 3;
    k = ( i + 2 ) % 3;
    t = _zDouble2Prod2( q[j][0], q[k][1], -1, q[j][1], q[k][0] );
    det = _zDouble2Add( det, _zDouble2Mul( _zDouble2Prod2( q[i][0], q[i][0], 1, q[i][1], q[i][1] ), t ) );
  }
  if( fabs( det.h ) > ZEO_INCIRCLE2D_ERRBOUND2 * perm )
    return det.h > 0 ? 1 : -1;
  if( !exact ) return _zInCircle2DExact( a, b, c, d );
  /* the determinant of the differences is exact */
  for( n=0, i=0; i<3; i++ ){
    j = ( i + 1 ) % 3;
    k = ( i + 2 ) % 3;
    nm = zAddExpansionTripleProd(  0, m,  p[j][0], p[k][1], 1 );
    nm = zAddExpansionTripleProd( nm, m, -p[j][1], p[k][0], 1 );
    n = _zAddExpansionSqrNormProd( n, e, p[i], 1, nm, m );
  }
  return zSgnExpansion( n, e );
}

/* in-circle test of four 2D points. */
int zInCircle2D(const double a[], const double b[], const double c[], const double d[])
{
  double p[2], q[2], r[2], m[6], lp, lq, lr, det, perm;
  int i;

  for( i=0; i<2; i++ ){
    p[i] = a[i] - d[i];
    q[i] = b[i] - d[i];
    r[i] = c[i] - d[i];
  }
  m[0] = q[0] * r[1]; m[1] = q[1] * r[0];
  m[2] = r[0] * p[1]; m[3] = r[1] * p[0];
  m[4] = p[0] * q[1]; m[5] = p[1] * q[0];
  lp = p[0] * p[0] + p[1] * p[1];
  lq = q[0] * q[0] + q[1] * q[1];
  lr = r[0] * r[0] + r[1] * r[1];
  det = lp * ( m[0] - m[1] ) + lq * ( m[2] - m[3] ) + lr * ( m[4] - m[5] );
  perm = lp * ( fabs( m[0] ) + fabs( m[1] ) )
       + lq * ( fabs( m[2] ) + fabs( m[3] ) )
       + lr * ( fabs( m[4] ) + fabs( m[5] ) );
  if( fabs( det ) > ZEO_INCIRCLE2D_ERRBOUND * perm )
    return det > 0 ? 1 : -1;
  return _zInCircle2DAdaptive( a, b, c, d, perm );
}

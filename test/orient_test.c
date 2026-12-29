#include <zeo/zeo.h>

/* exact values of orientations of points with integer coordinates. The coordinates are small
 * enough for the determinants not to overflow. */
long det3_int(const long a[], const long b[], const long c[], const long d[])
{
  long p[3], q[3], r[3];
  int i;

  for( i=0; i<3; i++ ){
    p[i] = b[i] - a[i];
    q[i] = c[i] - a[i];
    r[i] = d[i] - a[i];
  }
  return p[0]*(q[1]*r[2]-q[2]*r[1]) - p[1]*(q[0]*r[2]-q[2]*r[0]) + p[2]*(q[0]*r[1]-q[1]*r[0]);
}

long det2_int(const long a[], const long b[], const long c[], int i, int j)
{
  return (b[i]-a[i])*(c[j]-a[j]) - (b[j]-a[j])*(c[i]-a[i]);
}

int sgn(long x){ return x > 0 ? 1 : ( x < 0 ? -1 : 0 ); }

/* integer points: random, coplanar and perturbed from coplanar ones */
void create_points_int(long a[], long b[], long c[], long d[], int mode)
{
  long s1, s2;
  int i;

  for( i=0; i<3; i++ ){
    a[i] = zRandI( -10000, 10000 );
    b[i] = zRandI( -10000, 10000 );
    c[i] = zRandI( -10000, 10000 );
  }
  if( mode == 0 ){
    for( i=0; i<3; i++ ) d[i] = zRandI( -10000, 10000 );
    return;
  }
  s1 = zRandI( -3, 3 );
  s2 = zRandI( -3, 3 );
  for( i=0; i<3; i++ ) d[i] = a[i] + s1*(b[i]-a[i]) + s2*(c[i]-a[i]);
  if( mode == 2 ) d[zRandI(0,2)] += zRandI(0,1) ? 1 : -1;
  if( mode == 3 ) /* collinear */
    for( i=0; i<3; i++ ) c[i] = a[i] + s1*(b[i]-a[i]);
}

/* points scaled by a power of two and translated by an integer exactly */
void to_vec3d(const long x[], double scale, long offset, zVec3D *v)
{
  int i;

  for( i=0; i<3; i++ ) v->e[i] = (double)( x[i] + offset ) * scale;
}

void assert_orient(void)
{
  long a[3], b[3], c[3], d[3], offset;
  zVec3D va, vb, vc, vd;
  zVec2D wa, wb, wc;
  double scale;
  int i, k, mode, testnum = 10000;
  bool result3 = true, result2 = true, result2d = true, result_zero = true;

  for( i=0; i<testnum; i++ ){
    create_points_int( a, b, c, d, ( mode = i % 4 ) );
    scale = ldexp( 1.0, zRandI(-60,60) );
    offset = i % 3 == 0 ? (long)zRandI(-1000000,1000000) * 4096 : 0;
    to_vec3d( a, scale, offset, &va );
    to_vec3d( b, scale, offset, &vb );
    to_vec3d( c, scale, offset, &vc );
    to_vec3d( d, scale, offset, &vd );
    if( zVec3DOrient3D( &va, &vb, &vc, &vd ) != sgn( det3_int( a, b, c, d ) ) ) result3 = false;
    if( ( mode == 1 || mode == 3 ) && zVec3DOrient3D( &va, &vb, &vc, &vd ) != 0 ) result_zero = false;
    k = zRandI( 0, 2 );
    if( zVec3DOrient2D( &va, &vb, &vc, k ) != sgn( det2_int( a, b, c, (k+1)%3, (k+2)%3 ) ) ) result2 = false;
    zVec2DCreate( &wa, va.c.x, va.c.y );
    zVec2DCreate( &wb, vb.c.x, vb.c.y );
    zVec2DCreate( &wc, vc.c.x, vc.c.y );
    if( zVec2DOrient2D( &wa, &wb, &wc ) != sgn( det2_int( a, b, c, 0, 1 ) ) ) result2d = false;
  }
  zAssert( zVec3DOrient3D, result3 );
  zAssert( zVec3DOrient3D (coplanar points), result_zero );
  zAssert( zVec3DOrient2D, result2 );
  zAssert( zVec2DOrient2D, result2d );
}

/* random integer with a given number of bits up to 50 */
long rand_int(int bit)
{
  long x;

  x = ( (long)zRandI( 0, ( 1 << 25 ) - 1 ) << 25 ) + zRandI( 0, ( 1 << 25 ) - 1 );
  x >>= 50 - bit;
  return zRandI(0,1) ? x : -x;
}

/* two vectors nearly parallel to each other on a plane, the outer product of which is returned. It is
 * far smaller than the products of the components. */
long create_vec_parallel(long *px, long *py, long *qx, long *qy, int bit)
{
  long k, ex, ey;

  *px = rand_int( bit );
  *py = zRandI(0,1) ? rand_int( bit ) : *px + zRandI(-3,3);
  k = zRandI(-3,3);
  ex = zRandI(-1,1);
  ey = zRandI(-1,1);
  *qx = k * *px + ex;
  *qy = k * *py + ey;
  return *px * ey - *py * ex;
}

/* nearly degenerate points with coordinates of many digits, the determinants of which are not zero in
 * most cases but are smaller than the rounding errors of floating-point arithmetics. */
void assert_orient_near_degenerate(void)
{
  long a[3], b[3], c[3], d[3], p[3], q[3], det, s1, s2, dz;
  zVec3D va, vb, vc, vd;
  zVec2D wa, wb, wc;
  double scale;
  int i, j, x, y, z, testnum = 10000;
  bool result3 = true, result2 = true, result2d = true;

  for( i=0; i<testnum; i++ ){
    scale = ldexp( 1.0, zRandI(-60,60) );
    z = i % 3; x = ( z + 1 ) % 3; y = ( z + 2 ) % 3;
    for( j=0; j<3; j++ ) a[j] = rand_int( 50 );
    /* 3D: d = a + s1 p + s2 q + dz ez, so that the determinant is dz ( p x q )_z. */
    det = create_vec_parallel( &p[x], &p[y], &q[x], &q[y], 25 );
    p[z] = rand_int( 25 );
    q[z] = rand_int( 25 );
    s1 = zRandI(-3,3);
    s2 = zRandI(-3,3);
    dz = zRandI(-1,1);
    for( j=0; j<3; j++ ){
      b[j] = a[j] + p[j];
      c[j] = a[j] + q[j];
      d[j] = a[j] + s1*p[j] + s2*q[j];
    }
    d[z] += dz;
    to_vec3d( a, scale, 0, &va );
    to_vec3d( b, scale, 0, &vb );
    to_vec3d( c, scale, 0, &vc );
    to_vec3d( d, scale, 0, &vd );
    if( zVec3DOrient3D( &va, &vb, &vc, &vd ) != sgn( dz * det ) ) result3 = false;
    /* 2D */
    det = create_vec_parallel( &p[x], &p[y], &q[x], &q[y], 48 );
    for( j=0; j<3; j++ ){
      b[j] = a[j] + p[j];
      c[j] = a[j] + q[j];
    }
    to_vec3d( b, scale, 0, &vb );
    to_vec3d( c, scale, 0, &vc );
    if( zVec3DOrient2D( &va, &vb, &vc, (zAxis)z ) != sgn( det ) ) result2 = false;
    zVec2DCreate( &wa, va.e[x], va.e[y] );
    zVec2DCreate( &wb, vb.e[x], vb.e[y] );
    zVec2DCreate( &wc, vc.e[x], vc.e[y] );
    if( zVec2DOrient2D( &wa, &wb, &wc ) != sgn( det ) ) result2d = false;
  }
  zAssert( zVec3DOrient3D (nearly coplanar points), result3 );
  zAssert( zVec3DOrient2D (nearly collinear points), result2 );
  zAssert( zVec2DOrient2D (nearly collinear points), result2d );
}

/* nearly coplanar points, the differences between which are not exactly representable. Since d is the
 * middle point of b and c perturbed by dz along an axis, the orientation is that of a, b and c projected
 * along the axis multiplied by the sign of dz. */
void assert_orient_inexact_difference(void)
{
  long b[3], c[3], d[3];
  zVec3D va, vb, vc, vd;
  double scale;
  int i, j, dz, o, testnum = 10000;
  zAxis axis;
  bool result = true, result_zero = true, result_perm = true, result_coincident = true;

  for( i=0; i<testnum; i++ ){
    scale = ldexp( 1.0, zRandI(-60,60) );
    axis = (zAxis)( i % 3 );
    for( j=0; j<3; j++ ){
      b[j] = rand_int( 50 );
      c[j] = b[j] + 2 * rand_int( zRandI(1,48) );
      d[j] = ( b[j] + c[j] ) / 2;
      va.e[j] = zRandF(-1,1) * ldexp( scale, zRandI(0,48) );
    }
    to_vec3d( b, scale, 0, &vb );
    to_vec3d( c, scale, 0, &vc );
    to_vec3d( d, scale, 0, &vd );
    if( zVec3DOrient3D( &va, &vb, &vc, &vd ) != 0 ) result_zero = false;
    d[(int)axis] += ( dz = zRandI(0,1) ? 1 : -1 );
    to_vec3d( d, scale, 0, &vd );
    o = dz * zVec3DOrient2D( &va, &vb, &vc, axis );
    if( zVec3DOrient3D( &va, &vb, &vc, &vd ) != o ) result = false;
    if( zVec3DOrient3D( &vb, &vc, &va, &vd ) != o ||
        zVec3DOrient3D( &vb, &va, &vc, &vd ) !=-o ||
        zVec3DOrient3D( &vd, &va, &vb, &vc ) !=-o ||
        zVec3DOrient3D( &vc, &vd, &va, &vb ) != o ) result_perm = false;
    if( zVec3DOrient3D( &va, &vb, &vc, &va ) != 0 || zVec3DOrient3D( &va, &vb, &vc, &vb ) != 0 ||
        zVec3DOrient3D( &va, &vb, &vc, &vc ) != 0 || zVec3DOrient3D( &va, &vb, &vb, &vc ) != 0 ||
        zVec3DOrient3D( &va, &va, &vb, &vc ) != 0 ) result_coincident = false;
  }
  zAssert( zVec3DOrient3D (inexact differences), result );
  zAssert( zVec3DOrient3D (inexact differences, coplanar points), result_zero );
  zAssert( zVec3DOrient3D (inexact differences, permutation), result_perm );
  zAssert( zVec3DOrient3D (coincident points), result_coincident );
}

/* exact value of the in-circle determinant of points with integer coordinates */
long incircle_int(const long a[], const long b[], const long c[], const long d[])
{
  long p[2], q[2], r[2];
  int i;

  for( i=0; i<2; i++ ){
    p[i] = a[i] - d[i];
    q[i] = b[i] - d[i];
    r[i] = c[i] - d[i];
  }
  return ( p[0]*p[0] + p[1]*p[1] ) * ( q[0]*r[1] - q[1]*r[0] )
       + ( q[0]*q[0] + q[1]*q[1] ) * ( r[0]*p[1] - r[1]*p[0] )
       + ( r[0]*r[0] + r[1]*r[1] ) * ( p[0]*q[1] - p[1]*q[0] );
}

void to_vec2d(const long x[], double scale, long offset, zVec2D *v)
{
  zVec2DCreate( v, (double)( x[0] + offset ) * scale, (double)( x[1] - offset ) * scale );
}

/* points with integer coordinates: random, concyclic and perturbed from concyclic ones */
void assert_incircle(void)
{
  const long circle[][2] = { { 65, 0 }, { 63, 16 }, { 60, 25 }, { 56, 33 }, { 52, 39 }, { 39, 52 }, { 33, 56 }, { 25, 60 }, { 16, 63 }, { 0, 65 } };
  long x[4][2], offset;
  zVec2D v[4];
  double scale;
  int i, j, k, s, testnum = 10000;
  bool result = true, result_zero = true;

  for( i=0; i<testnum; i++ ){
    for( j=0; j<4; j++ ){
      if( i % 3 == 0 ){
        x[j][0] = zRandI( -5000, 5000 );
        x[j][1] = zRandI( -5000, 5000 );
      } else{
        k = zRandI( 0, 9 );
        x[j][0] = circle[k][0] * ( zRandI(0,1) ? 70 : -70 );
        x[j][1] = circle[k][1] * ( zRandI(0,1) ? 70 : -70 );
      }
    }
    if( i % 3 == 2 ) x[zRandI(0,3)][zRandI(0,1)] += zRandI(0,1) ? 1 : -1;
    scale = ldexp( 1.0, zRandI(-60,60) );
    offset = i % 2 ? (long)zRandI(-1000000,1000000) * 4096 : 0;
    for( j=0; j<4; j++ ) to_vec2d( x[j], scale, offset, &v[j] );
    s = zVec2DInCircle2D( &v[0], &v[1], &v[2], &v[3] );
    if( s != sgn( incircle_int( x[0], x[1], x[2], x[3] ) ) ) result = false;
    if( i % 3 == 1 && s != 0 ) result_zero = false;
  }
  zAssert( zVec2DInCircle2D, result );
  zAssert( zVec2DInCircle2D (concyclic points), result_zero );
}

/* corners of a rectangle, which are exactly concyclic, with coordinates the differences of which are not
 * representable. A corner is moved by the smallest amount. */
void assert_incircle_inexact_diff(void)
{
  zVec2D v[4], p;
  double x[2], y[2], e;
  int i, j, s, testnum = 10000;
  bool result = true, result_zero = true;

  for( i=0; i<testnum; i++ ){
    x[0] = -zRandF( 0.1, 1 ) * ldexp( 1.0, zRandI(-20,20) );
    x[1] =  zRandF( 0.1, 1 ) * ldexp( 1.0, zRandI(-20,20) );
    y[0] = -zRandF( 0.1, 1 ) * ldexp( 1.0, zRandI(-20,20) );
    y[1] =  zRandF( 0.1, 1 ) * ldexp( 1.0, zRandI(-20,20) );
    zVec2DCreate( &v[0], x[0], y[0] );
    zVec2DCreate( &v[1], x[1], y[0] );
    zVec2DCreate( &v[2], x[1], y[1] );
    zVec2DCreate( &v[3], x[0], y[1] );
    j = i % 4;
    if( zVec2DInCircle2D( &v[(j+1)%4], &v[(j+2)%4], &v[(j+3)%4], &v[j] ) != 0 ) result_zero = false;
    zVec2DCopy( &v[j], &p );
    s = zRandI(0,1) ? 1 : -1; /* outward or inward */
    e = 1 + s * 2 * DBL_EPSILON;
    if( zRandI(0,1) ) p.c.x *= e; else p.c.y *= e;
    if( zVec2DInCircle2D( &v[(j+1)%4], &v[(j+2)%4], &v[(j+3)%4], &p ) != -s ) result = false;
    if( zVec2DInCircle2D( &v[(j+2)%4], &v[(j+1)%4], &v[(j+3)%4], &p ) !=  s ) result = false;
  }
  zAssert( zVec2DInCircle2D (inexact differences), result );
  zAssert( zVec2DInCircle2D (inexact differences, concyclic points), result_zero );
}

/* exact value of the in-sphere determinant of points with integer coordinates. The absolute values of
 * the coordinates have to be at most 1000 for the determinant not to overflow. */
long insphere_int(const long a[], const long b[], const long c[], const long d[], const long e[])
{
  const long zero[] = { 0, 0, 0 };
  long p[4][3], l[4];
  int i, j;

  for( j=0; j<3; j++ ){
    p[0][j] = a[j] - e[j];
    p[1][j] = b[j] - e[j];
    p[2][j] = c[j] - e[j];
    p[3][j] = d[j] - e[j];
  }
  for( i=0; i<4; i++ ) l[i] = p[i][0]*p[i][0] + p[i][1]*p[i][1] + p[i][2]*p[i][2];
  return l[0] * det3_int( zero, p[1], p[2], p[3] ) - l[1] * det3_int( zero, p[0], p[2], p[3] )
       + l[2] * det3_int( zero, p[0], p[1], p[3] ) - l[3] * det3_int( zero, p[0], p[1], p[2] );
}

#define SPHERE_POINT_MAX 1000

/* points with integer coordinates on a sphere, the center of which is at the origin */
int create_sphere_int(long p[][3], long r)
{
  long x, y, z;
  int n = 0;

  for( x=-r; x<=r; x++ )
    for( y=-r; y<=r; y++ )
      for( z=-r; z<=r; z++ )
        if( x*x + y*y + z*z == r*r && n < SPHERE_POINT_MAX ){
          p[n][0] = x; p[n][1] = y; p[n++][2] = z;
        }
  return n;
}

/* points with integer coordinates: random, cospherical and perturbed from cospherical ones */
void assert_insphere(void)
{
  long sphere[SPHERE_POINT_MAX][3], x[5][3], offset;
  zVec3D v[5];
  double scale;
  int i, j, k, l, s, n, testnum = 10000;
  bool result = true, result_zero = true, result_perm = true;

  n = create_sphere_int( sphere, 45 );
  for( i=0; i<testnum; i++ ){
    for( j=0; j<5; j++ ){
      k = zRandI( 0, n-1 );
      for( l=0; l<3; l++ )
        x[j][l] = i % 3 == 0 ? zRandI( -999, 999 ) : sphere[k][l] * 22;
    }
    if( i % 3 == 2 ) x[zRandI(0,4)][zRandI(0,2)] += zRandI(0,1) ? 1 : -1;
    scale = ldexp( 1.0, zRandI(-60,60) );
    offset = i % 2 ? (long)zRandI(-1000000,1000000) * 4096 : 0;
    for( j=0; j<5; j++ ) to_vec3d( x[j], scale, offset, &v[j] );
    s = zVec3DInSphere3D( &v[0], &v[1], &v[2], &v[3], &v[4] );
    if( s != sgn( insphere_int( x[0], x[1], x[2], x[3], x[4] ) ) ) result = false;
    if( i % 3 == 1 && s != 0 ) result_zero = false;
    if( zVec3DInSphere3D( &v[1], &v[0], &v[2], &v[3], &v[4] ) !=-s ||
        zVec3DInSphere3D( &v[1], &v[2], &v[0], &v[3], &v[4] ) != s ||
        zVec3DInSphere3D( &v[4], &v[1], &v[2], &v[3], &v[0] ) !=-s ) result_perm = false;
  }
  zAssert( zVec3DInSphere3D, result );
  zAssert( zVec3DInSphere3D (cospherical points), result_zero );
  zAssert( zVec3DInSphere3D (permutation), result_perm );
}

/* corners of a box, which are exactly cospherical, with coordinates the differences of which are not
 * representable. A corner is moved by the smallest amount. */
void assert_insphere_inexact_diff(void)
{
  zVec3D v[8], p;
  double x[3][2];
  int i, j, k, o, s, id[8], testnum = 5000;
  bool result = true, result_zero = true, result_coincident = true;

  for( i=0; i<testnum; i++ ){
    for( j=0; j<3; j++ ){
      x[j][0] = -zRandF( 0.1, 1 ) * ldexp( 1.0, zRandI(-20,20) );
      x[j][1] =  zRandF( 0.1, 1 ) * ldexp( 1.0, zRandI(-20,20) );
    }
    for( j=0; j<8; j++ ){
      zVec3DCreate( &v[j], x[0][j&1], x[1][(j>>1)&1], x[2][(j>>2)&1] );
      id[j] = j;
    }
    /* five corners chosen at random */
    for( j=0; j<5; j++ ){
      k = zRandI( j, 7 );
      s = id[j]; id[j] = id[k]; id[k] = s;
    }
    o = zVec3DOrient3D( &v[id[0]], &v[id[1]], &v[id[2]], &v[id[3]] );
    if( zVec3DInSphere3D( &v[id[0]], &v[id[1]], &v[id[2]], &v[id[3]], &v[id[4]] ) != 0 ) result_zero = false;
    for( j=0; j<4; j++ )
      if( zVec3DInSphere3D( &v[id[0]], &v[id[1]], &v[id[2]], &v[id[3]], &v[id[j]] ) != 0 ) result_coincident = false;
    zVec3DCopy( &v[id[4]], &p );
    s = zRandI(0,1) ? 1 : -1; /* outward or inward */
    p.e[zRandI(0,2)] *= 1 + s * 2 * DBL_EPSILON;
    if( zVec3DInSphere3D( &v[id[0]], &v[id[1]], &v[id[2]], &v[id[3]], &p ) != -s * o ) result = false;
  }
  zAssert( zVec3DInSphere3D (inexact differences), result );
  zAssert( zVec3DInSphere3D (inexact differences, cospherical points), result_zero );
  zAssert( zVec3DInSphere3D (coincident points), result_coincident );
}

int main(int argc, char *argv[])
{
  zRandInit();
  assert_orient();
  assert_orient_near_degenerate();
  assert_orient_inexact_difference();
  assert_incircle();
  assert_incircle_inexact_diff();
  assert_insphere();
  assert_insphere_inexact_diff();
  return EXIT_SUCCESS;
}

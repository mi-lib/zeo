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

int main(int argc, char *argv[])
{
  zRandInit();
  assert_orient();
  assert_orient_near_degenerate();
  assert_orient_inexact_difference();
  return EXIT_SUCCESS;
}

#include <zeo/zeo.h>

#define N 1000
#define TESTNUM 100

double rand_affine(zMat3D *a, zVec3D *b)
{
  double det;
  int i;

  do{
    for( i=0; i<9; i++ ) a->e[i/3][i%3] = zRandF(-5,5);
    det = fabs( zMat3DDet( a ) );
  } while( det < 1 );
  zVec3DCreate( b, zRandF(-10,10), zRandF(-10,10), zRandF(-10,10) );
  return det;
}

void xform_points(const zMat3D *a, const zVec3D *b, zVec3DArray *array)
{
  zVec3D *p;
  int i;

  for( i=0; i<zArraySize(array); i++ ){
    p = zArrayElem(array,i);
    zMulMat3DVec3DDRC( a, p );
    zVec3DAddDRC( p, b );
  }
}

/* vertices of a cube, whose bounding ellipsoid is a ball with the radius sqrt(3), and points in it */
void generate_cube(zVec3DArray *array, int n)
{
  int i;

  zVec3DArrayAlloc( array, n );
  for( i=0; i<n; i++ )
    if( i < 8 )
      zVec3DCreate( zArrayElem(array,i), i&1 ? 1 : -1, i&2 ? 1 : -1, i&4 ? 1 : -1 );
    else
      zVec3DCreate( zArrayElem(array,i), zRandF(-1,1), zRandF(-1,1), zRandF(-1,1) );
}

void generate_points(zVec3DArray *array, int n)
{
  int i;

  zVec3DArrayAlloc( array, n );
  for( i=0; i<n; i++ )
    zVec3DCreatePolar( zArrayElem(array,i), zRandF(-1,1), zRandF(-zPI,zPI), zRandF(-0.5*zPI,0.5*zPI) );
}

zEllips3D *bounding_ellips(const zVec3DArray *array, zEllips3D *be)
{
  zVec3DData data;
  zEllips3D *ret;

  zVec3DDataAssignArray( &data, array );
  ret = zVec3DDataBoundingEllips( &data, be );
  zVec3DDataDestroy( &data );
  return ret;
}

/* maximum of the implicit function of the ellipsoid at the points, which is one on the surface, where the
 * axes with the zero radii are ignored */
double max_level(const zEllips3D *be, const zVec3DArray *array)
{
  zVec3D d;
  double l, l_max = 0;
  int i, j;

  for( i=0; i<zArraySize(array); i++ ){
    zVec3DSub( zArrayElem(array,i), zEllips3DCenter(be), &d );
    for( l=0, j=0; j<3 && zEllips3DRadius(be,j)>0; j++ )
      l += zSqr( zVec3DInnerProd( &d, zEllips3DAxis(be,j) ) / zEllips3DRadius(be,j) );
    l_max = zMax( l_max, l );
  }
  return l_max;
}

bool check_frame(const zEllips3D *be)
{
  zVec3D z;

  zVec3DOuterProd( zEllips3DAxis(be,0), zEllips3DAxis(be,1), &z );
  return zIsTol( zVec3DNorm(zEllips3DAxis(be,0)) - 1, zTOL ) && zIsTol( zVec3DNorm(zEllips3DAxis(be,1)) - 1, zTOL ) &&
         zIsTol( zVec3DInnerProd(zEllips3DAxis(be,0),zEllips3DAxis(be,1)), zTOL ) && zVec3DDist( &z, zEllips3DAxis(be,2) ) < zTOL &&
         zEllips3DRadiusX(be) >= zEllips3DRadiusY(be) && zEllips3DRadiusY(be) >= zEllips3DRadiusZ(be);
}

/* square root of the determinant of the shape matrix given by the multiplicative algorithm for the dual
 * problem, which is a lower bound of the product of the radii */
double lower_bound(const zVec3DArray *array, int iter)
{
  double *w, ret = 0;
  zMat3D s, s_inv;
  zVec3D c, d, sd;
  int i, j, k;

  w = zAlloc( double, zArraySize(array) );
  for( i=0; i<zArraySize(array); i++ ) w[i] = 1.0 / zArraySize(array);
  while( --iter >= 0 ){
    zVec3DZero( &c );
    for( i=0; i<zArraySize(array); i++ ) zVec3DCatDRC( &c, w[i], zArrayElem(array,i) );
    zMat3DZero( &s );
    for( i=0; i<zArraySize(array); i++ ){
      zVec3DSub( zArrayElem(array,i), &c, &d );
      for( j=0; j<3; j++ )
        for( k=0; k<3; k++ ) s.e[j][k] += 3 * w[i] * d.e[j] * d.e[k];
    }
    ret = sqrt( zMat3DDet( &s ) );
    zMat3DInv( &s, &s_inv );
    for( i=0; i<zArraySize(array); i++ ){
      zVec3DSub( zArrayElem(array,i), &c, &d );
      zMulMat3DVec3D( &s_inv, &d, &sd );
      w[i] *= ( 1 + 3 * zVec3DInnerProd( &d, &sd ) ) / 4;
    }
  }
  free( w );
  return ret;
}

void assert_boundingellips_cube(void)
{
  zVec3DArray array;
  zEllips3D be;
  zMat3D a;
  zVec3D b, v, av;
  double det, s;
  int i, j;
  bool result = true;

  for( i=0; i<TESTNUM; i++ ){
    generate_cube( &array, N );
    det = rand_affine( &a, &b );
    xform_points( &a, &b, &array );
    if( !bounding_ellips( &array, &be ) || !check_frame( &be ) || max_level( &be, &array ) > 1 + zTOL ||
        !zIsTol( zEllips3DRadiusX(&be)*zEllips3DRadiusY(&be)*zEllips3DRadiusZ(&be) / ( det * 3 * sqrt(3) ) - 1, 1e-9 ) ||
        zVec3DDist( zEllips3DCenter(&be), &b ) > 1e-9 ) result = false;
    /* the support function of the ellipsoid along each axis */
    for( j=0; j<3; j++ ){
      zVec3DCopy( zEllips3DAxis(&be,j), &v );
      zMulMat3DTVec3D( &a, &v, &av );
      s = sqrt(3) * zVec3DNorm( &av );
      if( !zIsTol( zEllips3DRadius(&be,j) / s - 1, 1e-6 ) ) result = false;
    }
    zVec3DArrayFree( &array );
  }
  zAssert( zVec3DDataBoundingEllips (affine transformation of a cube), result );
}

void assert_boundingellips_random(void)
{
  zVec3DArray array;
  zEllips3D be;
  zMat3D a;
  zVec3D b;
  double r, rl, det;
  int i;
  bool result = true;

  for( i=0; i<TESTNUM; i++ ){
    generate_points( &array, zRandI(4,40) );
    bounding_ellips( &array, &be );
    r = zEllips3DRadiusX(&be) * zEllips3DRadiusY(&be) * zEllips3DRadiusZ(&be);
    rl = lower_bound( &array, 2000 );
    if( !check_frame( &be ) || max_level( &be, &array ) > 1 + zTOL || rl > r * ( 1 + 1e-9 ) || rl < r * 0.99 ) result = false;
    /* invariance to affine transformations */
    det = rand_affine( &a, &b );
    xform_points( &a, &b, &array );
    bounding_ellips( &array, &be );
    if( !zIsTol( zEllips3DRadiusX(&be)*zEllips3DRadiusY(&be)*zEllips3DRadiusZ(&be) / ( r * det ) - 1, 1e-6 ) ) result = false;
    zVec3DArrayFree( &array );
  }
  zAssert( zVec3DDataBoundingEllips (random sets), result );
}

void assert_boundingellips_thin(void)
{
  zVec3DArray array;
  zEllips3D be;
  zMat3D r;
  zVec3D *p, b;
  const double thickness = 1e-6;
  int i, j;
  bool result = true;

  for( i=0; i<TESTNUM; i++ ){
    generate_cube( &array, N );
    for( j=0; j<N; j++ ){
      p = zArrayElem(&array,j);
      p->c.x *= 2;
      p->c.z *= thickness;
    }
    zMat3DFromZYX( &r, zRandF(-zPI,zPI), zRandF(-zPI,zPI), zRandF(-zPI,zPI) );
    zVec3DCreate( &b, zRandF(-1,1), zRandF(-1,1), zRandF(-1,1) );
    xform_points( &r, &b, &array );
    bounding_ellips( &array, &be );
    if( !check_frame( &be ) || max_level( &be, &array ) > 1 + zTOL ||
        !zIsTol( zEllips3DRadiusX(&be) / ( 2*sqrt(3) ) - 1, 1e-6 ) ||
        !zIsTol( zEllips3DRadiusY(&be) / sqrt(3) - 1, 1e-6 ) ||
        !zIsTol( zEllips3DRadiusZ(&be) / ( sqrt(3)*thickness ) - 1, 1e-6 ) ) result = false;
    zVec3DArrayFree( &array );
  }
  zAssert( zVec3DDataBoundingEllips (thin sets), result );
}

void assert_boundingellips_degenerate(void)
{
  zVec3DArray array;
  zEllips3D be;
  zMat3D r;
  zVec3D *p, b;
  double radius[3];
  int i, j, dim, n;
  bool result = true;

  for( i=0; i<TESTNUM; i++ ){
    for( dim=0; dim<3; dim++ ){ /* a point, a line segment and a rectangle */
      n = dim == 0 && i == 0 ? 1 : 50;
      generate_cube( &array, n );
      for( j=0; j<n; j++ ){
        p = zArrayElem(&array,j);
        p->c.x *= dim > 0 ? 2 : 0;
        p->c.y *= dim > 1 ? 1 : 0;
        p->c.z = 0;
      }
      radius[0] = dim > 0 ? 2*sqrt(dim) : 0;
      radius[1] = dim > 1 ? sqrt(dim) : 0;
      radius[2] = 0;
      zMat3DFromZYX( &r, zRandF(-zPI,zPI), zRandF(-zPI,zPI), zRandF(-zPI,zPI) );
      zVec3DCreate( &b, zRandF(-1,1), zRandF(-1,1), zRandF(-1,1) );
      xform_points( &r, &b, &array );
      if( !bounding_ellips( &array, &be ) || !check_frame( &be ) || zVec3DDist( zEllips3DCenter(&be), &b ) > zTOL ) result = false;
      for( j=0; j<3; j++ )
        if( !zIsTol( zEllips3DRadius(&be,j) - radius[j], zTOL ) ) result = false;
      if( max_level( &be, &array ) > 1 + zTOL ) result = false;
      zVec3DArrayFree( &array );
    }
  }
  zAssert( zVec3DDataBoundingEllips (degenerate sets), result );
}

void assert_boundingellips_empty(void)
{
  zVec3DData data;
  zEllips3D be;
  bool result;

  zVec3DDataInitList( &data );
  zEchoOff();
  result = zVec3DDataBoundingEllips( &data, &be ) == NULL;
  zEchoOn();
  zVec3DDataDestroy( &data );
  zAssert( zVec3DDataBoundingEllips (empty set), result );
}

int main(void)
{
  zRandInit();
  assert_boundingellips_cube();
  assert_boundingellips_random();
  assert_boundingellips_thin();
  assert_boundingellips_degenerate();
  assert_boundingellips_empty();
  return 0;
}

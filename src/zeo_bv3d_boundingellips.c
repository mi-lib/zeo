/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_bv3d_boundingellips - 3D bounding volume: bounding ellipsoid.
 */

#include <zeo/zeo_bv3d.h>

/* The minimum-volume enclosing ellipsoid is found by solving the dual problem, namely, the D-optimal
 * design, which is to find nonnegative weights w_i of points p_i that maximize
 *   log det M - (d+1) sum w_i,  M = sum w_i q_i q_i^T,  q_i = [ p_i^T 1 ]^T,
 * where d is the dimension of the space spanned by the points. The solution satisfies
 *   k_ii = d+1 if w_i > 0 and k_ii <= d+1 if w_i = 0,  where k_ij = q_i^T M^-1 q_j,
 * and the center and the shape of the ellipsoid are the weighted mean and covariance of the points.
 *
 * It is solved by an active set method. Only the points with positive weights, which are about ten at
 * most, are dealt with in Newton's method, where the Hessian matrix is -[ k_ij^2 ]. Since the function is
 * self-concordant, the damped Newton's method monotonically increases it. A point is discarded when its
 * weight becomes zero, and the point farthest outside of the ellipsoid is added when the weights converge.
 *
 * The points are transformed in advance to a coordinate system defined by a large simplex of the points,
 * since the problem is invariant to affine transformations. The simplex also gives the dimension d and
 * the initial weights. */

#define ZEO_BOUNDINGELLIPS_POINT_NUM_MAX 16                       /* maximum number of points with weights */
#define ZEO_BOUNDINGELLIPS_FLAT_TOL      ( 16 * DBL_EPSILON )     /* tolerance of flatness relative to coordinates */
#define ZEO_BOUNDINGELLIPS_WEIGHT_TOL    ( 1.0e-12 )              /* tolerance of convergence of weights */
#define ZEO_BOUNDINGELLIPS_TOL           ( 1.0e-10 )              /* tolerance of points outside of the ellipsoid */
#define ZEO_BOUNDINGELLIPS_RIDGE         ( 1.0e-13 )              /* regularization of the Hessian matrix */

typedef struct{
  zVec3D *point; /* points in the normalized coordinate system */
  int point_num; /* number of points */
  int dim;       /* dimension of the space spanned by the points */
  zVec3D org;    /* origin of the normalized coordinate system */
  zMat3D att;    /* axes of the normalized coordinate system */
  double scale[3];   /* scales along the axes */
  /* points with weights */
  int num;
  int id[ZEO_BOUNDINGELLIPS_POINT_NUM_MAX];
  double weight[ZEO_BOUNDINGELLIPS_POINT_NUM_MAX];
  /* ellipsoid in the normalized coordinate system */
  double weight_sum;
  zVec3D center;
  zMat3D shape;
  zMat3D shape_inv;
} _zBoundingEllips3D;

/* find the point of which the component orthogonal to the first dim axes is the largest. */
static int _zBoundingEllips3DFurthest(const _zBoundingEllips3D *be, zVec3D *dir, double *dist)
{
  zVec3D d;
  double l;
  int i, j, id = 0;

  *dist = 0;
  zVec3DZero( dir );
  for( i=0; i<be->point_num; i++ ){
    zVec3DSub( &be->point[i], &be->org, &d );
    for( j=0; j<be->dim; j++ )
      zVec3DCatDRC( &d, -zVec3DInnerProd(&d,&be->att.v[j]), &be->att.v[j] );
    if( ( l = zVec3DNorm( &d ) ) > *dist ){
      *dist = l;
      zVec3DCopy( &d, dir );
      id = i;
    }
  }
  return id;
}

/* find a large simplex of the points, and define the normalized coordinate system. */
static void _zBoundingEllips3DNormalize(_zBoundingEllips3D *be)
{
  zVec3D d;
  double tol = 0;
  int i, j;

  for( i=0; i<be->point_num; i++ )
    for( j=0; j<3; j++ )
      tol = zMax( tol, fabs(be->point[i].e[j]) );
  tol *= ZEO_BOUNDINGELLIPS_FLAT_TOL;
  /* the origin is a point far from the first one, which is a vertex of the convex hull. */
  be->dim = 0;
  zVec3DCopy( &be->point[0], &be->org );
  be->id[0] = _zBoundingEllips3DFurthest( be, &d, &be->scale[0] );
  zVec3DCopy( &be->point[be->id[0]], &be->org );
  zMat3DIdent( &be->att );
  for( be->num=1; be->dim<3; be->dim++, be->num++ ){
    be->id[be->num] = _zBoundingEllips3DFurthest( be, &d, &be->scale[be->dim] );
    if( be->scale[be->dim] <= tol ) break;
    for( j=0; j<be->dim; j++ ) /* reorthogonalization */
      zVec3DCatDRC( &d, -zVec3DInnerProd(&d,&be->att.v[j]), &be->att.v[j] );
    zVec3DNormalizeNC( &d, &be->att.v[be->dim] );
  }
  if( be->dim == 1 )
    zVec3DOrthoSpace( &be->att.v[0], &be->att.v[1], &be->att.v[2] );
  if( be->dim == 2 )
    zVec3DOuterProd( &be->att.v[0], &be->att.v[1], &be->att.v[2] );
  for( i=be->dim; i<3; i++ ) be->scale[i] = 0;
  for( i=0; i<be->num; i++ ) be->weight[i] = 1.0 / be->num;
  for( i=0; i<be->point_num; i++ ){
    zVec3DSubDRC( &be->point[i], &be->org );
    zMulMat3DTVec3DDRC( &be->att, &be->point[i] );
    for( j=0; j<3; j++ )
      be->point[i].e[j] = j < be->dim ? be->point[i].e[j] / be->scale[j] : 0;
  }
}

/* weighted mean and covariance of the points. The components of the covariance along the axes to which the
 * points do not spread are set for those of the identity matrix. */
static void _zBoundingEllips3DShape(_zBoundingEllips3D *be)
{
  zVec3D d;
  int i, j, k;

  be->weight_sum = 0;
  zVec3DZero( &be->center );
  for( i=0; i<be->num; i++ ){
    be->weight_sum += be->weight[i];
    zVec3DCatDRC( &be->center, be->weight[i], &be->point[be->id[i]] );
  }
  zVec3DDivDRC( &be->center, be->weight_sum );
  zMat3DZero( &be->shape );
  for( i=0; i<be->num; i++ ){
    zVec3DSub( &be->point[be->id[i]], &be->center, &d );
    for( j=0; j<3; j++ )
      for( k=0; k<3; k++ )
        be->shape.e[j][k] += be->weight[i] / be->weight_sum * d.e[j] * d.e[k];
  }
  for( i=be->dim; i<3; i++ ) be->shape.e[i][i] = 1;
  zMat3DInv( &be->shape, &be->shape_inv );
}

/* squared distance of a point from the center with respect to the metric of the covariance */
static double _zBoundingEllips3DSqrDist(const _zBoundingEllips3D *be, const zVec3D *p)
{
  zVec3D d, sd;

  zVec3DSub( p, &be->center, &d );
  zMulMat3DVec3D( &be->shape_inv, &d, &sd );
  return zVec3DInnerProd( &d, &sd );
}

/* solve a linear equation with a symmetric positive-definite matrix by Cholesky decomposition. */
static bool _zBoundingEllips3DSolve(double a[][ZEO_BOUNDINGELLIPS_POINT_NUM_MAX], double x[], int n)
{
  int i, j, k;

  for( i=0; i<n; i++ ){
    for( j=0; j<=i; j++ ){
      for( k=0; k<j; k++ ) a[i][j] -= a[i][k] * a[j][k];
      if( j < i )
        a[i][j] /= a[j][j];
      else{
        if( a[i][i] <= 0 ) return false;
        a[i][i] = sqrt( a[i][i] );
      }
    }
    for( k=0; k<i; k++ ) x[i] -= a[i][k] * x[k];
    x[i] /= a[i][i];
  }
  for( i=n-1; i>=0; i-- ){
    for( k=i+1; k<n; k++ ) x[i] -= a[k][i] * x[k];
    x[i] /= a[i][i];
  }
  return true;
}

/* discard a point with a weight. */
static void _zBoundingEllips3DDiscard(_zBoundingEllips3D *be, int i)
{
  be->num--;
  be->id[i] = be->id[be->num];
  be->weight[i] = be->weight[be->num];
}

/* update the weights by the damped Newton's method. It returns the false value if they converge. */
static bool _zBoundingEllips3DUpdate(_zBoundingEllips3D *be)
{
  double h[ZEO_BOUNDINGELLIPS_POINT_NUM_MAX][ZEO_BOUNDINGELLIPS_POINT_NUM_MAX];
  double g[ZEO_BOUNDINGELLIPS_POINT_NUM_MAX], dw[ZEO_BOUNDINGELLIPS_POINT_NUM_MAX];
  double err = 0, dec = 0, step;
  zVec3D d[ZEO_BOUNDINGELLIPS_POINT_NUM_MAX], sd;
  int i, j, id = -1;

  _zBoundingEllips3DShape( be );
  for( i=0; i<be->num; i++ ){
    zVec3DSub( &be->point[be->id[i]], &be->center, &d[i] );
    zMulMat3DVec3D( &be->shape_inv, &d[i], &sd );
    for( j=0; j<=i; j++ )
      h[i][j] = ( 1 + zVec3DInnerProd( &sd, &d[j] ) ) / be->weight_sum;
    dw[i] = g[i] = h[i][i] - ( be->dim + 1 );
    err = zMax( err, fabs(g[i]) );
    for( j=0; j<=i; j++ ) h[i][j] = zSqr( h[i][j] );
    h[i][i] *= 1 + ZEO_BOUNDINGELLIPS_RIDGE;
  }
  if( err <= ZEO_BOUNDINGELLIPS_WEIGHT_TOL * ( be->dim + 1 ) ) return false;
  if( !_zBoundingEllips3DSolve( h, dw, be->num ) ) return false;
  for( i=0; i<be->num; i++ ) dec += g[i] * dw[i];
  dec = sqrt( zMax( dec, 0 ) );
  step = dec < 0.25 ? 1 : 1 / ( 1 + dec );
  for( i=0; i<be->num; i++ )
    if( be->weight[i] + step * dw[i] <= 0 ){
      step = -be->weight[i] / dw[i];
      id = i;
    }
  for( i=0; i<be->num; i++ ) be->weight[i] += step * dw[i];
  if( id >= 0 ) _zBoundingEllips3DDiscard( be, id );
  return true;
}

/* add the point farthest outside of the ellipsoid. It returns the false value if no point is outside. */
static bool _zBoundingEllips3DAdd(_zBoundingEllips3D *be)
{
  double m, m_max = 0;
  int i, id = 0;

  for( i=0; i<be->point_num; i++ )
    if( ( m = _zBoundingEllips3DSqrDist( be, &be->point[i] ) ) > m_max ){
      m_max = m;
      id = i;
    }
  if( m_max <= be->dim * ( 1 + ZEO_BOUNDINGELLIPS_TOL ) ) return false;
  for( i=0; i<be->num; i++ )
    if( be->id[i] == id ) return false; /* unable to be improved any more */
  if( be->num == ZEO_BOUNDINGELLIPS_POINT_NUM_MAX ) return false;
  be->id[be->num] = id;
  be->weight[be->num++] = 0;
  return true;
}

/* find the axes and the radii from the shape in the normalized coordinate system by Jacobi's method,
 * where the scales along the axes are factored out so that small radii are also accurate. */
static void _zBoundingEllips3DAxis(const _zBoundingEllips3D *be, zVec3D axis[], double radius[])
{
  zVec3D a[3], v; /* rows of the matrix whose left singular vectors are the axes */
  zMat3D l;
  double s, t, z, aa, bb, ab;
  int i, j, k, iter;
  bool converged = false;

  zMat3DZero( &l ); /* Cholesky decomposition */
  for( i=0; i<be->dim; i++ )
    for( j=0; j<=i; j++ ){
      for( s=be->shape.e[j][i], k=0; k<j; k++ ) s -= l.e[k][i] * l.e[k][j];
      l.e[j][i] = j < i ? s / l.e[j][j] : sqrt( zMax( s, 0 ) );
    }
  for( i=0; i<3; i++ ){
    for( j=0; j<3; j++ ) a[i].e[j] = be->scale[i] * l.e[j][i];
    zVec3DCopy( &be->att.v[i], &axis[i] );
  }
  for( iter=0; !converged && iter<ZM_MAX_ITER_NUM; iter++ )
    for( converged=true, i=0; i<2; i++ )
      for( j=i+1; j<3; j++ ){
        aa = zVec3DSqrNorm( &a[i] );
        bb = zVec3DSqrNorm( &a[j] );
        ab = zVec3DInnerProd( &a[i], &a[j] );
        if( fabs( ab ) <= 2 * DBL_EPSILON * sqrt( aa ) * sqrt( bb ) ) continue;
        converged = false;
        z = ( bb - aa ) / ( 2 * ab );
        t = ( z < 0 ? -1 : 1 ) / ( fabs( z ) + sqrt( 1 + z*z ) );
        s = 1 / sqrt( 1 + t*t );
#define _zBoundingEllips3DRotate(v1,v2) do{\
  zVec3DCopy( v1, &v );\
  zVec3DCatDRC( v1, -t, v2 ); zVec3DMulDRC( v1, s );\
  zVec3DCatDRC( v2, t, &v );  zVec3DMulDRC( v2, s );\
} while(0)
        _zBoundingEllips3DRotate( &a[i], &a[j] );
        _zBoundingEllips3DRotate( &axis[i], &axis[j] );
      }
  for( i=0; i<3; i++ ) radius[i] = sqrt( be->dim ) * zVec3DNorm( &a[i] );
  for( i=0; i<2; i++ ) /* descending order */
    for( j=2; j>i; j-- )
      if( radius[j] > radius[j-1] ){
        zSwap( double, radius[j], radius[j-1] );
        zSwap( zVec3D, axis[j], axis[j-1] );
      }
  zVec3DOuterProd( &axis[0], &axis[1], &axis[2] );
}

/* bounding ellipsoid of 3D points. */
zEllips3D *zVec3DDataBoundingEllips(zVec3DData *data, zEllips3D *be)
{
  _zBoundingEllips3D _be;
  zVec3D *v, center, axis[3], d;
  double radius[3], m, m_max;
  int i, iter;

  if( zVec3DDataIsEmpty( data ) ){
    ZRUNERROR( ZEO_ERR_EMPTYSET );
    return NULL;
  }
  if( !( _be.point = zAlloc( zVec3D, zVec3DDataSize(data) ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  zVec3DDataRewind( data );
  for( _be.point_num=0; ( v = zVec3DDataFetch( data ) ); )
    zVec3DCopy( v, &_be.point[_be.point_num++] );
  _zBoundingEllips3DNormalize( &_be );
  if( _be.dim > 0 ){
    for( iter=0; iter<ZM_MAX_ITER_NUM; iter++ )
      if( !_zBoundingEllips3DUpdate( &_be ) && !_zBoundingEllips3DAdd( &_be ) ) break;
    if( iter == ZM_MAX_ITER_NUM ) ZM_ITER_WARN( ZM_MAX_ITER_NUM );
  }
  _zBoundingEllips3DShape( &_be );
  for( i=0; i<3; i++ ) center.e[i] = _be.center.e[i] * _be.scale[i];
  zMulMat3DVec3DDRC( &_be.att, &center );
  zVec3DAddDRC( &center, &_be.org );
  _zBoundingEllips3DAxis( &_be, axis, radius );
  /* scale the ellipsoid to exactly enclose all points. */
  zVec3DDataRewind( data );
  for( m_max=0; ( v = zVec3DDataFetch( data ) ); ){
    zVec3DSub( v, &center, &d );
    for( m=0, i=0; i<_be.dim; i++ )
      m += zSqr( zVec3DInnerProd( &d, &axis[i] ) / radius[i] );
    m_max = zMax( m_max, m );
  }
  m_max = sqrt( m_max );
  zEllips3DCreate( be, &center, &axis[0], &axis[1], &axis[2], radius[0]*m_max, radius[1]*m_max, radius[2]*m_max, 0 );
  free( _be.point );
  return be;
}

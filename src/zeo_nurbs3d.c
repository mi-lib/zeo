/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_nurbs3d - NURBS curve / surface.
 */

#include <zeo/zeo_nurbs3d.h>

/* check if a NURBS curve / surface is empty. */
static bool _zNURBS3DIsEmpty(const zNURBS3D *nurbs)
{
  return !nurbs->param[0].knot || !nurbs->param[1].knot || !zArray2Buf(&nurbs->cpnet);
}

/* allocate a NURBS curve / surface. */
bool zNURBS3DAlloc(zNURBS3D *nurbs, int size1, int size2, int order1, int order2)
{
  int i, j;

  zNURBS3DInit( nurbs );
  if( order1 < 0 || order2 < 0 || size1 <= order1 || size2 <= order2 ){
    ZRUNERROR( ZEO_ERR_NURBS_INVALID_ORDER );
    return false;
  }
  if( !zBSplineParamAlloc( &nurbs->param[0], order1, size1, 0 ) ||
      !zBSplineParamAlloc( &nurbs->param[1], order2, size2, 0 ) ){
    zNURBS3DDestroy( nurbs );
    return false;
  }
  zArray2Alloc( &nurbs->cpnet, zNURBS3DCPCell, size1, size2 );
  if( !zArray2Buf(&nurbs->cpnet) ){
    ZALLOCERROR();
    zNURBS3DDestroy( nurbs );
    return false;
  }
  zBSplineParamKnotInit( &nurbs->param[0] );
  zBSplineParamKnotInit( &nurbs->param[1] );
  for( i=0; i<size1; i++ )
    for( j=0; j<size2; j++ ){
      zNURBS3DSetWeight( nurbs, i, j, 1.0 );
      zVec3DZero( zNURBS3DCP(nurbs,i,j) );
    }
  return true;
}

/* initialize a NURBS curve / surface. */
zNURBS3D *zNURBS3DInit(zNURBS3D *nurbs)
{
  zBSplineParamInit( &nurbs->param[0] );
  zBSplineParamInit( &nurbs->param[1] );
  zArray2Init( &nurbs->cpnet );
  return nurbs;
}

/* destroy a NURBS curve / surface. */
void zNURBS3DDestroy(zNURBS3D *nurbs)
{
  zBSplineParamFree( &nurbs->param[0] );
  zBSplineParamFree( &nurbs->param[1] );
  zArray2Free( &nurbs->cpnet );
  zNURBS3DInit( nurbs );
}

/* copy a NURBS curve / surface. */
zNURBS3D *zNURBS3DCopy(const zNURBS3D *src, zNURBS3D *dest)
{
  if( !zBSplineParamCopy( &src->param[0], &dest->param[0] ) ||
      !zBSplineParamCopy( &src->param[1], &dest->param[1] ) ){
    return NULL;
  }
  if( zNURBS3DCPNum(src,0) != zNURBS3DCPNum(dest,0) ||
      zNURBS3DCPNum(src,1) != zNURBS3DCPNum(dest,1) ){
    ZRUNERROR( ZEO_ERR_NURBS_SIZEMISMATCH );
    return NULL;
  }
  memcpy( (void *)zArray2Buf(&dest->cpnet), (void *)zArray2Buf(&src->cpnet), zNURBS3DCPNum(src,0)*zNURBS3DCPNum(src,1)*sizeof(zNURBS3DCPCell) );
  return dest;
}

/* clone a NURBS curve / surface. */
zNURBS3D *zNURBS3DClone(const zNURBS3D *src, zNURBS3D *dest)
{
  if( !zNURBS3DAlloc( dest, zNURBS3DCPNum(src,0), zNURBS3DCPNum(src,1), zNURBS3DOrder(src,0), zNURBS3DOrder(src,1) ) )
    return NULL;
  return zNURBS3DCopy( src, dest );
}

/* mirror a NURBS curve / surface about specified axis.
 * The direction of the first parameter is reversed, since otherwise the normal vectors are directed to
 * the opposite side. A curve is not affected by it, since it has only one control point in the axis. */
zNURBS3D *zNURBS3DMirror(const zNURBS3D *src, zNURBS3D *dest, zAxis axis)
{
  int i, j, n;

  if( axis != zX && axis != zY && axis != zZ ){
    ZRUNERROR( ZEO_ERR_INVALID_AXIS, axis );
    return NULL;
  }
  if( !zNURBS3DClone( src, dest ) ) return NULL;
  n = zNURBS3DKnotNum(src,0);
  for( i=0; i<n; i++ )
    zNURBS3DSetKnot( dest, 0, i, zNURBS3DKnot(src,0,0) + zNURBS3DKnot(src,0,n-1) - zNURBS3DKnot(src,0,n-1-i) );
  n = zNURBS3DCPNum(src,0);
  for( i=0; i<n; i++ )
    for( j=0; j<zNURBS3DCPNum(src,1); j++ ){
      zNURBS3DSetWeight( dest, i, j, zNURBS3DWeight(src,n-1-i,j) );
      zNURBS3DSetCP( dest, i, j, zNURBS3DCP(src,n-1-i,j) );
      zNURBS3DCP(dest,i,j)->e[(int)axis] *= -1;
    }
  return dest;
}

/* transform control points of a NURBS curve / surface. */
zNURBS3D *zNURBS3DXform(const zNURBS3D *src, const zFrame3D *f, zNURBS3D *dest)
{
  int i, j;

  if( !zNURBS3DCopy( src, dest ) ) return NULL;
  for( i=0; i<zNURBS3DCPNum(dest,0); i++ )
    for( j=0; j<zNURBS3DCPNum(dest,1); j++ )
      zXform3D( f, zNURBS3DCP(src,i,j), zNURBS3DCP(dest,i,j) );
  return dest;
}

/* inversely transform control points of a NURBS curve / surface. */
zNURBS3D *zNURBS3DXformInv(const zNURBS3D *src, const zFrame3D *f, zNURBS3D *dest)
{
  int i, j;

  if( !zNURBS3DCopy( src, dest ) ) return NULL;
  for( i=0; i<zNURBS3DCPNum(dest,0); i++ )
    for( j=0; j<zNURBS3DCPNum(dest,1); j++ )
      zXform3DInv( f, zNURBS3DCP(src,i,j), zNURBS3DCP(dest,i,j) );
  return dest;
}

/* a control point and weight of a net, where i is the index in the axis, and j is that in the other. */
#define _zNURBS3DCPNetCell(cpnet,axis,i,j) ( (axis) == 0 ? zArray2ElemNC(cpnet,i,j) : zArray2ElemNC(cpnet,j,i) )

/* number of values for a control point multiplied by the weight and the weight */
#define ZNURBS3D_CPW_DIM 4

/* prepare for insertion (dn=1) or deletion (dn=-1) of a knot in an axis. A net to store the resultant
 * control points is allocated in cpnet. The control points multiplied by the weights and the weights are
 * copied to an array to be returned, where a vacancy for an inserted control point is put at the end. */
static double *_zNURBS3DKnotEditPrepare(const zNURBS3D *nurbs, int axis, int dn, zNURBS3DCPNet *cpnet)
{
  const zNURBS3DCPCell *cell;
  double *array, *p;
  int i, j, n1, n2;

  zArray2Init( cpnet );
  if( axis != 0 && axis != 1 ){
    ZRUNERROR( ZEO_ERR_INVALID_AXIS, axis );
    return NULL;
  }
  if( _zNURBS3DIsEmpty( nurbs ) ){
    ZRUNERROR( ZEO_ERR_NURBS_EMPTY );
    return NULL;
  }
  n1 = zNURBS3DCPNum( nurbs, axis );
  n2 = zNURBS3DCPNum( nurbs, 1-axis );
  if( !( array = zAlloc( double, ( n1 + 1 ) * n2 * ZNURBS3D_CPW_DIM ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  if( n1 + dn > 0 ){ /* otherwise, there is no knot to be deleted */
    zArray2Alloc( cpnet, zNURBS3DCPCell, axis == 0 ? n1 + dn : n2, axis == 0 ? n2 : n1 + dn );
    if( !zArray2Buf(cpnet) ){
      free( array );
      return NULL;
    }
  }
  for( p=array, i=0; i<n1; i++ )
    for( j=0; j<n2; j++, p+=ZNURBS3D_CPW_DIM ){
      cell = _zNURBS3DCPNetCell( &nurbs->cpnet, axis, i, j );
      zVec3DMul( &cell->cp, cell->w, (zVec3D *)p );
      p[3] = cell->w;
    }
  return array;
}

/* replace the control points with those after insertion (dn=1) or deletion (dn=-1) of a knot in an axis.
 * Those from the i1-th to the i2-th are taken from an array, and the others are just copied in order not to
 * be affected by rounding errors. For the same reason, the positions are kept if all the original control
 * points concerned are at the same position, so that poles are not broken. */
static void _zNURBS3DKnotEditFinish(zNURBS3D *nurbs, int axis, int dn, const double *array, int i1, int i2, zNURBS3DCPNet *cpnet)
{
  const zNURBS3DCPCell *src;
  zNURBS3DCPCell *cell;
  const double *p;
  int i, j, n1, n2;
  bool is_same;

  n1 = zArray2Size( cpnet, axis );
  n2 = zArray2Size( cpnet, 1-axis );
  for( j=0; j<n2; j++ ){
    src = _zNURBS3DCPNetCell( &nurbs->cpnet, axis, i1-1, j );
    for( is_same=true, i=i1; is_same && i<=( dn > 0 ? i2 : i2+2 ); i++ )
      is_same = zVec3DMatch( &src->cp, &_zNURBS3DCPNetCell(&nurbs->cpnet,axis,i,j)->cp );
    for( i=0; i<n1; i++ ){
      cell = _zNURBS3DCPNetCell( cpnet, axis, i, j );
      memcpy( (void *)cell, (void *)_zNURBS3DCPNetCell(&nurbs->cpnet,axis,i>i2?i-dn:i,j), sizeof(zNURBS3DCPCell) );
      if( i < i1 || i > i2 ) continue;
      p = array + ( i*n2 + j ) * ZNURBS3D_CPW_DIM;
      cell->w = p[3];
      if( !is_same && p[3] != 0 ) zVec3DDiv( (const zVec3D *)p, p[3], &cell->cp );
    }
  }
  zArray2Free( &nurbs->cpnet );
  zArray2Assign( &nurbs->cpnet, zArray2RowSize(cpnet), zArray2ColSize(cpnet), zArray2Buf(cpnet) );
  nurbs->cpnet.mode = ZEDA_ARRAY_ALLOCATED;
  zArray2Init( cpnet );
}

/* insert a knot to a NURBS curve / surface. */
int zNURBS3DInsertKnot(zNURBS3D *nurbs, int axis, double t)
{
  zNURBS3DCPNet cpnet;
  double *array;
  int r;

  if( !( array = _zNURBS3DKnotEditPrepare( nurbs, axis, 1, &cpnet ) ) ) return -1;
  if( ( r = zBSplineParamInsertKnot( &nurbs->param[axis], t, array, zNURBS3DCPNum(nurbs,1-axis), ZNURBS3D_CPW_DIM ) ) >= 0 )
    _zNURBS3DKnotEditFinish( nurbs, axis, 1, array, r - zNURBS3DOrder(nurbs,axis), r-1, &cpnet );
  zArray2Free( &cpnet );
  free( array );
  return r;
}

/* delete a knot from a NURBS curve / surface. */
bool zNURBS3DDeleteKnot(zNURBS3D *nurbs, int axis, int i, double tol)
{
  zNURBS3DCPNet cpnet;
  double *array;
  bool ret;

  if( !( array = _zNURBS3DKnotEditPrepare( nurbs, axis, -1, &cpnet ) ) ) return false;
  if( ( ret = zBSplineParamDeleteKnot( &nurbs->param[axis], i, array, zNURBS3DCPNum(nurbs,1-axis), ZNURBS3D_CPW_DIM, tol ) ) )
    _zNURBS3DKnotEditFinish( nurbs, axis, -1, array, i - zNURBS3DOrder(nurbs,axis), i-2, &cpnet );
  zArray2Free( &cpnet );
  free( array );
  return ret;
}

/* compute a vector on a NURBS curve / surface. */
zVec3D *zNURBS3DVec(const zNURBS3D *nurbs, double u, double v, zVec3D *p)
{
  int su, sv, i, j;
  double bu, bv, dv, den;
  zVec3D tmp;

  if( _zNURBS3DIsEmpty( nurbs ) ) return NULL;
  su = zBSplineParamSeg( &nurbs->param[0], u );
  sv = zBSplineParamSeg( &nurbs->param[1], v );
  zVec3DZero( p );
  for( den=0, i=su-zNURBS3DOrder(nurbs,0); i<=su; i++ ){
    bu = zBSplineParamBasis( &nurbs->param[0], u, i, zNURBS3DOrder(nurbs,0), su );
    zVec3DZero( &tmp );
    for( dv=0, j=sv-zNURBS3DOrder(nurbs,1); j<=sv; j++ ){
      dv += bv = zNURBS3DWeight(nurbs,i,j) * zBSplineParamBasis( &nurbs->param[1], v, j, zNURBS3DOrder(nurbs,1), sv );
      zVec3DCatDRC( &tmp, bv, zNURBS3DCP(nurbs,i,j) );
    }
    zVec3DCatDRC( p, bu, &tmp );
    den += bu * dv;
  }
  return zIsTiny(den) ? NULL : zVec3DDivDRC( p, den );
}

/* a 3D vector on a NURBS surface and the derivatives of it with respect to the parameters. */
static zVec3D *_zNURBS3DVecDiff(const zNURBS3D *nurbs, double u, double v, zVec3D *p, zVec3D *tu, zVec3D *tv)
{
  int su, sv, i, j;
  double bu, bv, dbu, dbv, dv, ddv, dubv, budv, den;
  zVec3D pv_tmp, dpv_tmp;

  if( _zNURBS3DIsEmpty( nurbs ) ) return NULL;
  su = zBSplineParamSeg( &nurbs->param[0], u );
  sv = zBSplineParamSeg( &nurbs->param[1], v );
  zVec3DZero( p );
  zVec3DZero( tu );
  zVec3DZero( tv );
  for( den=dubv=budv=0, i=su-zNURBS3DOrder(nurbs,0); i<=su; i++ ){
    bu = zBSplineParamBasis( &nurbs->param[0], u, i, zNURBS3DOrder(nurbs,0), su );
    dbu = zBSplineParamBasisDiff( &nurbs->param[0], u, i, zNURBS3DOrder(nurbs,0), su, 1 );
    zVec3DZero( &pv_tmp );
    zVec3DZero( &dpv_tmp );
    for( dv=ddv=0, j=sv-zNURBS3DOrder(nurbs,1); j<=sv; j++ ){
      dv += bv = zNURBS3DWeight(nurbs,i,j) * zBSplineParamBasis( &nurbs->param[1], v, j, zNURBS3DOrder(nurbs,1), sv );
      ddv += dbv = zNURBS3DWeight(nurbs,i,j) * zBSplineParamBasisDiff( &nurbs->param[1], v, j, zNURBS3DOrder(nurbs,1), sv, 1 );
      zVec3DCatDRC( &pv_tmp, bv, zNURBS3DCP(nurbs,i,j) );
      zVec3DCatDRC( &dpv_tmp, dbv, zNURBS3DCP(nurbs,i,j) );
    }
    zVec3DCatDRC( p, bu, &pv_tmp );
    zVec3DCatDRC( tu, dbu, &pv_tmp );
    zVec3DCatDRC( tv, bu, &dpv_tmp );
    dubv += dbu * dv;
    budv += bu * ddv;
    den += bu * dv;
  }
  if( zIsTiny(den) ) return NULL;
  zVec3DDivDRC( p, den );
  zVec3DCatDRC( tu, -dubv, p );
  zVec3DCatDRC( tv, -budv, p );
  zVec3DDivDRC( tu, den );
  zVec3DDivDRC( tv, den );
  return p;
}

/* a 3D vector on a NURBS surface and the normal and tangential vectors at it. */
zVec3D *zNURBS3DVecTSpace(const zNURBS3D *nurbs, double u, double v, zVec3D *p, zVec3D *n, zVec3D *t1, zVec3D *t2)
{
  zVec3D *tu, *tv, tu_tmp, tv_tmp;

  tu = t1 ? t1 : &tu_tmp;
  tv = t2 ? t2 : &tv_tmp;
  if( !_zNURBS3DVecDiff( nurbs, u, v, p, tu, tv ) ) return NULL;
  if( n ){
    zVec3DOuterProd( tu, tv, n );
    if( zVec3DIsTiny( n ) )
      zVec3DZero( n );
    else
      zVec3DNormalizeDRC( n, 0 );
  }
  if( t1 && !zVec3DIsTiny( t1 ) ) zVec3DNormalizeDRC( t1, 0 );
  if( t2 && !zVec3DIsTiny( t2 ) ) zVec3DNormalizeDRC( t2, 0 );
  return p;
}

/* number of divisions of a span of knots in an axis to find the initial guesses of the closest point,
 * which is multiplied by the order of the axis if it is more than 1. */
#define ZNURBS3D_CLOSEST_SAMPLE_LINEAR 2
#define ZNURBS3D_CLOSEST_SAMPLE 4
/* maximum number of iterations to find the closest point in a patch. */
#define ZNURBS3D_CLOSEST_MAX_ITER 100
/* number of samples and iterations to find the direction to leave a pole. */
#define ZNURBS3D_CLOSEST_POLE_SAMPLE 8
#define ZNURBS3D_CLOSEST_POLE_ITER 30
/* relative tolerances to identify positions and parameters of the closest points found from different
 * initial guesses, which are less accurate than the distances. */
#define ZNURBS3D_CLOSEST_POS_TOL 1.0e-6
#define ZNURBS3D_CLOSEST_BORDER_TOL 1.0e-9

/* The closest point on a NURBS surface is found by the branch-and-bound method.
 * The surface is divided by knots into patches, on each of which it is smooth. Since a patch is included
 * in the convex hull of the control points concerned with it, the distance to the bounding box of them is
 * a lower bound of the distance to the patch. The patches are examined in the ascending order of the lower
 * bounds, until the lower bound exceeds the minimum distance found so far. */

/* a patch of a NURBS surface */
typedef struct{
  double d;   /* lower bound of the squared distance */
  int seg[2]; /* segments of knots */
} _zNURBS3DPatch;

/* position and its derivatives at a point on a NURBS surface */
typedef struct{
  zVec3D s;
  zVec3D d[2];  /* s_u, s_v */
  zVec3D dd[3]; /* s_uu, s_uv, s_vv */
} _zNURBS3DDiff;

/* workspace to find the closest point */
typedef struct{
  const zNURBS3D *nurbs;
  const zVec3D *p;     /* the original point */
  _zNURBS3DPatch *heap; /* patches to be examined */
  int num;             /* number of patches */
  int seg[2];          /* segments of the current patch */
  double lo[2], hi[2]; /* ranges of the parameters in the current patch */
  int div[2];          /* numbers of divisions of a patch for sampling */
  double *buf;         /* buffer for the following arrays */
  double *basis[2];    /* basis functions and their derivatives */
  double *sample[2];   /* basis functions at samples */
  double *dist;        /* squared distances at samples */
  double *found;       /* parameters of the closest points found in the current patch */
  int num_found;       /* number of the closest points found in the current patch */
  double scale;        /* magnitude of coordinates */
  zVec3D cp;           /* the closest point */
  zVec3D norm;         /* pseudo-normal vector by the current patch at the closest point */
  double side;         /* positive or negative if the original point is on the side of the normal vector or not */
} _zNURBS3DClosestWork;

/* basis functions concerned with the current patch and their derivatives with respect to a parameter. */
static void _zNURBS3DClosestBasis(const _zNURBS3DClosestWork *work, int axis, double t, int diff, double *b)
{
  int i, order;

  order = zNURBS3DOrder( work->nurbs, axis );
  for( i=0; i<=order; i++ )
    b[i] = diff > order ? 0 :
      zBSplineParamBasisDiff( &work->nurbs->param[axis], t, work->seg[axis]-order+i, order, work->seg[axis], diff );
}

/* weighted sum of the control points concerned with the current patch, where b0 and b1 are the basis
 * functions or their derivatives. The sum of weights is returned. */
static double _zNURBS3DClosestSum(const _zNURBS3DClosestWork *work, const double *b0, const double *b1, zVec3D *s)
{
  double w, den = 0;
  int i, j, i0, j0;

  i0 = work->seg[0] - zNURBS3DOrder(work->nurbs,0);
  j0 = work->seg[1] - zNURBS3DOrder(work->nurbs,1);
  zVec3DZero( s );
  for( i=0; i<=zNURBS3DOrder(work->nurbs,0); i++ )
    for( j=0; j<=zNURBS3DOrder(work->nurbs,1); j++ ){
      den += w = zNURBS3DWeight(work->nurbs,i0+i,j0+j) * b0[i] * b1[j];
      zVec3DCatDRC( s, w, zNURBS3DCP(work->nurbs,i0+i,j0+j) );
    }
  return den;
}

/* squared distance to a point on the current patch. The infinity is returned if the point is not defined. */
static double _zNURBS3DClosestSqrDist(const _zNURBS3DClosestWork *work, const double *b0, const double *b1)
{
  zVec3D s;
  double den;

  if( zIsTiny( ( den = _zNURBS3DClosestSum( work, b0, b1, &s ) ) ) ) return HUGE_VAL;
  zVec3DDivDRC( &s, den );
  return zVec3DSqrDist( work->p, &s );
}

/* squared distance to a point on the current patch at the given parameters. */
static double _zNURBS3DClosestSqrDistParam(const _zNURBS3DClosestWork *work, const double x[])
{
  _zNURBS3DClosestBasis( work, 0, x[0], 0, work->basis[0] );
  _zNURBS3DClosestBasis( work, 1, x[1], 0, work->basis[1] );
  return _zNURBS3DClosestSqrDist( work, work->basis[0], work->basis[1] );
}

/* position and its derivatives up to the order of diff (1 or 2) at the given parameters. The derivatives
 * are one-sided on the borders of the current patch. */
static bool _zNURBS3DClosestDiff(const _zNURBS3DClosestWork *work, const double x[], int diff, _zNURBS3DDiff *r)
{
  const double *b[2][3];
  double den, w[2], ww;
  int i, k;

  for( i=0; i<2; i++ )
    for( k=0; k<=diff; k++ ){
      b[i][k] = work->basis[i] + k * ( zNURBS3DOrder(work->nurbs,i) + 1 );
      _zNURBS3DClosestBasis( work, i, x[i], k, work->basis[i] + k * ( zNURBS3DOrder(work->nurbs,i) + 1 ) );
    }
  if( zIsTiny( ( den = _zNURBS3DClosestSum( work, b[0][0], b[1][0], &r->s ) ) ) ) return false;
  zVec3DDivDRC( &r->s, den );
  for( i=0; i<2; i++ ){
    w[i] = _zNURBS3DClosestSum( work, b[0][i==0?1:0], b[1][i==0?0:1], &r->d[i] );
    zVec3DCatDRC( &r->d[i], -w[i], &r->s );
    zVec3DDivDRC( &r->d[i], den );
  }
  if( diff < 2 ) return true;
  for( i=0; i<3; i++ ){ /* (2,0), (1,1) and (0,2) */
    ww = _zNURBS3DClosestSum( work, b[0][2-i], b[1][i], &r->dd[i] );
    zVec3DCatDRC( &r->dd[i], -ww, &r->s );
    zVec3DCatDRC( &r->dd[i], -w[i==2?1:0], &r->d[i==0?0:1] );
    zVec3DCatDRC( &r->dd[i], -w[i==0?0:1], &r->d[i==2?1:0] );
    zVec3DDivDRC( &r->dd[i], den );
  }
  return true;
}

/* check if a point on the current patch is a pole with respect to the parameter of an axis, namely, if the
 * derivative of the position with respect to it vanishes. It is also regarded as a pole if the displacement
 * in the range of the parameter is as small as the rounding error of the position. */
static bool _zNURBS3DClosestIsPole(const _zNURBS3DClosestWork *work, const _zNURBS3DDiff *diff, int axis)
{
  double d;

  d = zVec3DNorm( &diff->d[axis] );
  return d <= zTOL * zVec3DNorm( &diff->d[1-axis] ) ||
         d * ( work->hi[axis] - work->lo[axis] ) <= zTOL * zVec3DNorm( &diff->s );
}

/* slope of the descent of the distance at a pole on a border of the current patch.
 * The derivative of the position with respect to the parameter of the axis vanishes at the pole. t is
 * the parameter in the axis, and q is that of the pole in the other axis. e is the error vector from the
 * pole to the original point. The cosine of the angle between e and the tangent vector to leave the pole
 * at t is returned. If h is not the null pointer, the difference of the parameter in the other axis that
 * minimizes the linear approximation of the distance is stored in it. */
static double _zNURBS3DClosestPoleSlope(const _zNURBS3DClosestWork *work, int axis, double t, double q, const zVec3D *e, double *h)
{
  _zNURBS3DDiff r;
  double x[2], d, norm;

  x[axis] = t;
  x[1-axis] = q;
  if( h ) *h = 0;
  if( !_zNURBS3DClosestDiff( work, x, 1, &r ) ) return -1;
  if( ( norm = zVec3DNorm( &r.d[1-axis] ) ) == 0 ) return -1;
  d = zVec3DInnerProd( e, &r.d[1-axis] ) / norm;
  if( h ) *h = d / norm;
  return ( q >= work->hi[1-axis] ? -d : d ) / zVec3DNorm( e );
}

/* leave a pole on a border of the current patch in the steepest descent direction of the distance.
 * The direction depends on the parameter of the axis with respect to which the derivative of the position
 * vanishes. The best one is bracketed by sampling, and is refined by the golden section search, since
 * the range of the parameter in which the distance decreases can be so narrow that no samples are in it.
 * The false value is returned if the distance does not decrease in any direction, namely, the pole is a
 * local minimum. */
static bool _zNURBS3DClosestLeavePole(const _zNURBS3DClosestWork *work, int axis, const zVec3D *e, double x[], double *f)
{
  const double g = 0.6180339887498949; /* golden ratio */
  double q, t, ts, te, t1, t2, c, c1, c2, w, h, y[2], fn;
  int i;

  q = x[1-axis];
  w = ( work->hi[axis] - work->lo[axis] ) / ZNURBS3D_CLOSEST_POLE_SAMPLE;
  for( t=work->lo[axis], c=-1, i=0; i<=ZNURBS3D_CLOSEST_POLE_SAMPLE; i++ ){
    t1 = _zMin( work->lo[axis] + w * i, work->hi[axis] );
    if( ( c1 = _zNURBS3DClosestPoleSlope( work, axis, t1, q, e, NULL ) ) > c ){ c = c1; t = t1; }
  }
  ts = _zMax( t - w, work->lo[axis] );
  te = _zMin( t + w, work->hi[axis] );
  t1 = te - g * ( te - ts ); c1 = _zNURBS3DClosestPoleSlope( work, axis, t1, q, e, NULL );
  t2 = ts + g * ( te - ts ); c2 = _zNURBS3DClosestPoleSlope( work, axis, t2, q, e, NULL );
  for( i=0; i<ZNURBS3D_CLOSEST_POLE_ITER; i++ )
    if( c1 > c2 ){
      te = t2; t2 = t1; c2 = c1;
      t1 = te - g * ( te - ts ); c1 = _zNURBS3DClosestPoleSlope( work, axis, t1, q, e, NULL );
    } else{
      ts = t1; t1 = t2; c1 = c2;
      t2 = ts + g * ( te - ts ); c2 = _zNURBS3DClosestPoleSlope( work, axis, t2, q, e, NULL );
    }
  if( c1 > c ){ c = c1; t = t1; }
  if( c2 > c ){ c = c2; t = t2; }
  if( c <= zTOL ) return false;
  _zNURBS3DClosestPoleSlope( work, axis, t, q, e, &h );
  y[axis] = t;
  for( i=0; i<ZNURBS3D_CLOSEST_POLE_ITER; i++, h*=0.5 ){
    y[1-axis] = zLimit( q + h, work->lo[1-axis], work->hi[1-axis] );
    if( ( fn = _zNURBS3DClosestSqrDistParam( work, y ) ) < *f ){
      x[0] = y[0];
      x[1] = y[1];
      *f = fn;
      return true;
    }
  }
  return false;
}

/* descend the squared distance in the current patch from an initial guess x by the projected Newton method.
 * For the half of the squared distance, the gradient is -J^T e and the Hessian matrix H is computed from
 * the second derivatives, where e is the error vector and J = [ s_u s_v ]. A parameter on a border is fixed
 * if the distance decreases outward. The damping factor l is increased until H + l D is positive definite
 * and the step decreases the distance, where D is the diagonal part of J^T J, which makes the steps
 * independent of the scales of the parameters. It is necessary near a pole, where s_u or s_v is small.
 * At a pole, where the derivative with respect to a parameter vanishes, the direction to leave it is found
 * separately. The local minimum of the squared distance is returned. */
static double _zNURBS3DClosestDescent(const _zNURBS3DClosestWork *work, double x[], double f)
{
  _zNURBS3DDiff r;
  zVec3D e;
  double g[2], norm[2], h[3], hd[2], l, det, y[2] = { 0, 0 }, fn = HUGE_VAL;
  bool is_free[2], is_pole[2];
  int iter, k;

  for( iter=0; iter<ZNURBS3D_CLOSEST_MAX_ITER; iter++ ){
    if( !_zNURBS3DClosestDiff( work, x, 2, &r ) ) break;
    zVec3DSub( work->p, &r.s, &e );
    if( ( f = zVec3DSqrNorm( &e ) ) == 0 ) break;
    for( k=0; k<2; k++ ) norm[k] = zVec3DNorm( &r.d[k] );
    if( norm[0] == 0 && norm[1] == 0 ) break;
    for( k=0; k<2; k++ ){
      is_pole[k] = _zNURBS3DClosestIsPole( work, &r, k );
      g[k] = is_pole[k] ? 0 : zVec3DInnerProd( &r.d[k], &e );
      is_free[k] = fabs( g[k] ) > zTOL * norm[k] * sqrt( f ) &&
        !( x[k] <= work->lo[k] && g[k] < 0 ) && !( x[k] >= work->hi[k] && g[k] > 0 );
    }
    if( !is_free[0] && !is_free[1] ){
      k = is_pole[0] ? 0 : 1;
      if( !is_pole[k] || ( x[1-k] > work->lo[1-k] && x[1-k] < work->hi[1-k] ) ||
          !_zNURBS3DClosestLeavePole( work, k, &e, x, &f ) ) break;
      continue;
    }
    /* a parameter whose gradient is zero is also moved unless it is on a border */
    for( k=0; k<2; k++ )
      if( !is_pole[k] && x[k] > work->lo[k] && x[k] < work->hi[k] ) is_free[k] = true;
    h[0] = zSqr(norm[0]) - zVec3DInnerProd( &e, &r.dd[0] );
    h[1] = is_free[0] && is_free[1] ? zVec3DInnerProd( &r.d[0], &r.d[1] ) - zVec3DInnerProd( &e, &r.dd[1] ) : 0;
    h[2] = zSqr(norm[1]) - zVec3DInnerProd( &e, &r.dd[2] );
    for( k=0; k<2; k++ )
      if( !is_free[k] ){ h[2*k] = norm[k] = 1; g[k] = 0; } /* fixed */
    for( l=0; l<1.0e12; l = l == 0 ? 1.0e-6 : l * 10 ){
      hd[0] = h[0] + l * zSqr(norm[0]);
      hd[1] = h[2] + l * zSqr(norm[1]);
      if( hd[0] <= 0 || hd[1] <= 0 || ( det = hd[0] * hd[1] - h[1] * h[1] ) <= zTOL * hd[0] * hd[1] ) continue;
      y[0] = zLimit( x[0] + ( hd[1] * g[0] - h[1] * g[1] ) / det, work->lo[0], work->hi[0] );
      y[1] = zLimit( x[1] + ( hd[0] * g[1] - h[1] * g[0] ) / det, work->lo[1], work->hi[1] );
      if( ( fn = _zNURBS3DClosestSqrDistParam( work, y ) ) < f ) break;
    }
    if( l >= 1.0e12 ) break; /* no step decreases the distance */
    x[0] = y[0];
    x[1] = y[1];
    f = fn;
  }
  return f;
}

/* lower bound of the squared distance to a patch, which is that to the bounding box of the control points
 * concerned with it. It is zero if one of the weights is negative, since the patch is not necessarily
 * included in the convex hull of the control points. */
static double _zNURBS3DClosestLowerBound(const zNURBS3D *nurbs, const zVec3D *p, const int seg[])
{
  zVec3D min, max;
  const zVec3D *cp;
  double d, bound = 0;
  int i, j, k;

  zVec3DCopy( zNURBS3DCP(nurbs,seg[0],seg[1]), &min );
  zVec3DCopy( &min, &max );
  for( i=seg[0]-zNURBS3DOrder(nurbs,0); i<=seg[0]; i++ )
    for( j=seg[1]-zNURBS3DOrder(nurbs,1); j<=seg[1]; j++ ){
      if( zNURBS3DWeight(nurbs,i,j) < 0 ) return 0;
      cp = zNURBS3DCP(nurbs,i,j);
      for( k=0; k<3; k++ ){
        if( cp->e[k] < min.e[k] ) min.e[k] = cp->e[k];
        if( cp->e[k] > max.e[k] ) max.e[k] = cp->e[k];
      }
    }
  for( k=0; k<3; k++ ){
    d = p->e[k] < min.e[k] ? min.e[k] - p->e[k] : p->e[k] > max.e[k] ? p->e[k] - max.e[k] : 0;
    bound += d * d;
  }
  return bound;
}

/* move the i-th patch down in the heap to keep the order of the lower bounds. */
static void _zNURBS3DClosestHeapify(_zNURBS3DClosestWork *work, int i)
{
  _zNURBS3DPatch tmp;
  int c;

  tmp = work->heap[i];
  for( ; ( c = 2 * i + 1 ) < work->num; i=c ){
    if( c + 1 < work->num && work->heap[c+1].d < work->heap[c].d ) c++;
    if( work->heap[c].d >= tmp.d ) break;
    work->heap[i] = work->heap[c];
  }
  work->heap[i] = tmp;
}

/* destroy workspace to find the closest point. */
static void _zNURBS3DClosestWorkDestroy(_zNURBS3DClosestWork *work)
{
  free( work->heap );
  free( work->buf );
}

/* create workspace to find the closest point, and make a heap of patches. */
static bool _zNURBS3DClosestWorkCreate(_zNURBS3DClosestWork *work, const zNURBS3D *nurbs, const zVec3D *p)
{
  _zNURBS3DPatch *patch;
  int i, j, n[2];

  work->nurbs = nurbs;
  work->p = p;
  work->scale = 0;
  for( i=0; i<3; i++ )
    work->scale = _zMax( work->scale, _zMax( fabs( p->e[i] ), fabs( zNURBS3DCP(nurbs,0,0)->e[i] ) ) );
  zVec3DZero( &work->cp );
  zVec3DZero( &work->norm );
  work->side = 0;
  for( i=0; i<2; i++ ){
    n[i] = zNURBS3DOrder(nurbs,i) + 1;
    work->div[i] = zNURBS3DOrder(nurbs,i) > 1 ?
      ZNURBS3D_CLOSEST_SAMPLE * zNURBS3DOrder(nurbs,i) : ZNURBS3D_CLOSEST_SAMPLE_LINEAR;
  }
  work->heap = zAlloc( _zNURBS3DPatch, ( zNURBS3DCPNum(nurbs,0) - n[0] + 1 ) * ( zNURBS3DCPNum(nurbs,1) - n[1] + 1 ) );
  work->buf = zAlloc( double, n[0] * ( work->div[0] + 4 ) + n[1] * ( work->div[1] + 4 ) + 3 * ( work->div[0] + 1 ) * ( work->div[1] + 1 ) );
  if( !work->heap || !work->buf ){
    ZALLOCERROR();
    _zNURBS3DClosestWorkDestroy( work );
    return false;
  }
  work->basis[0] = work->buf;
  work->basis[1] = work->basis[0] + n[0] * 3;
  work->sample[0] = work->basis[1] + n[1] * 3;
  work->sample[1] = work->sample[0] + n[0] * ( work->div[0] + 1 );
  work->dist = work->sample[1] + n[1] * ( work->div[1] + 1 );
  work->found = work->dist + ( work->div[0] + 1 ) * ( work->div[1] + 1 );
  for( work->num=0, i=n[0]-1; i<zNURBS3DCPNum(nurbs,0); i++ ){
    if( zNURBS3DKnot(nurbs,0,i+1) <= zNURBS3DKnot(nurbs,0,i) ) continue;
    for( j=n[1]-1; j<zNURBS3DCPNum(nurbs,1); j++ ){
      if( zNURBS3DKnot(nurbs,1,j+1) <= zNURBS3DKnot(nurbs,1,j) ) continue;
      patch = &work->heap[work->num++];
      patch->seg[0] = i;
      patch->seg[1] = j;
      patch->d = _zNURBS3DClosestLowerBound( nurbs, p, patch->seg );
    }
  }
  for( i=work->num/2-1; i>=0; i-- )
    _zNURBS3DClosestHeapify( work, i );
  return true;
}

/* pop the patch with the least lower bound from the heap, and set it for the current patch. */
static void _zNURBS3DClosestPopPatch(_zNURBS3DClosestWork *work)
{
  int i;

  for( i=0; i<2; i++ ){
    work->seg[i] = work->heap[0].seg[i];
    work->lo[i] = zNURBS3DKnot(work->nurbs,i,work->seg[i]);
    work->hi[i] = zNURBS3DKnot(work->nurbs,i,work->seg[i]+1);
  }
  if( --work->num > 0 ){
    work->heap[0] = work->heap[work->num];
    _zNURBS3DClosestHeapify( work, 0 );
  }
}

/* check if the (i,j) sample is a local minimum of the distance among the adjacent ones. Only the first one
 * is chosen from samples at the same distance. */
static bool _zNURBS3DClosestSampleIsMin(const _zNURBS3DClosestWork *work, int i, int j)
{
  double d, dn;
  int k, l, n;

  n = work->div[1] + 1;
  if( ( d = work->dist[i*n+j] ) == HUGE_VAL ) return false;
  for( k=_zMax(i-1,0); k<=_zMin(i+1,work->div[0]); k++ )
    for( l=_zMax(j-1,0); l<=_zMin(j+1,work->div[1]); l++ ){
      dn = work->dist[k*n+l];
      if( dn < d || ( dn == d && k*n+l < i*n+j ) ) return false;
    }
  return true;
}

/* add the normal vector of a corner between two tangent vectors t1 and t2 weighted by the angle between
 * them to the pseudo-normal vector. */
static void _zNURBS3DClosestAddCornerNorm(_zNURBS3DClosestWork *work, const zVec3D *t1, const zVec3D *t2)
{
  zVec3D n;
  double area;

  zVec3DOuterProd( t1, t2, &n );
  if( ( area = zVec3DNorm( &n ) ) <= zTOL * zVec3DNorm( t1 ) * zVec3DNorm( t2 ) ) return;
  zVec3DCatDRC( &work->norm, atan2( area, zVec3DInnerProd( t1, t2 ) ) / area, &n );
}

/* check if the current patch has area. Patches of a surface converted from a polyhedron can be collapsed
 * into line segments. It is checked at the center, since the area also vanishes at a pole. */
static bool _zNURBS3DClosestPatchHasArea(const _zNURBS3DClosestWork *work)
{
  _zNURBS3DDiff r;
  zVec3D n;
  double x[2];
  int k;

  for( k=0; k<2; k++ )
    x[k] = 0.5 * ( work->lo[k] + work->hi[k] );
  if( !_zNURBS3DClosestDiff( work, x, 1, &r ) ) return false;
  zVec3DOuterProd( &r.d[0], &r.d[1], &n );
  return zVec3DNorm( &n ) > zTOL * _zMax( zVec3DSqrNorm( &r.d[0] ), zVec3DSqrNorm( &r.d[1] ) );
}

/* add the normal vector of the current patch at the closest point weighted by the angle that the patch
 * subtends at the point to the pseudo-normal vector based on the following method:
 *  J. A. Baerentzen and H. Aanaes, Signed Distance Computation Using the Angle Weighted Pseudonormal,
 *  IEEE Transactions on Visualization and Computer Graphics, 11(3):243-253, 2005. */
static void _zNURBS3DClosestAddNorm(_zNURBS3DClosestWork *work, const double x[], const _zNURBS3DDiff *diff)
{
  _zNURBS3DDiff r;
  zVec3D t[2];
  double y[2], tol;
  int side[2], i, k;

  for( k=0; k<2; k++ ){ /* 1 and -1 at the lower and upper borders, respectively, and 0 inside of the patch */
    tol = ZNURBS3D_CLOSEST_BORDER_TOL * ( work->hi[k] - work->lo[k] );
    side[k] = x[k] <= work->lo[k] + tol ? 1 : x[k] >= work->hi[k] - tol ? -1 : 0;
  }
  for( k=0; k<2; k++ ){
    if( !_zNURBS3DClosestIsPole( work, diff, k ) ) continue;
    if( side[1-k] == 0 ) return;
    /* a pole, around which the directions to leave it are turned */
    y[1-k] = x[1-k];
    for( i=0; i<=ZNURBS3D_CLOSEST_POLE_SAMPLE; i++ ){
      y[k] = i == ZNURBS3D_CLOSEST_POLE_SAMPLE ? work->hi[k] :
        work->lo[k] + ( work->hi[k] - work->lo[k] ) * i / ZNURBS3D_CLOSEST_POLE_SAMPLE;
      if( !_zNURBS3DClosestDiff( work, y, 1, &r ) ) return;
      zVec3DMul( &r.d[1-k], side[1-k], &t[1] );
      if( i > 0 ){
        if( ( k == 0 ) == ( side[1-k] > 0 ) )
          _zNURBS3DClosestAddCornerNorm( work, &t[1], &t[0] );
        else
          _zNURBS3DClosestAddCornerNorm( work, &t[0], &t[1] );
      }
      zVec3DCopy( &t[1], &t[0] );
    }
    return;
  }
  if( side[0] != 0 && side[1] != 0 ){ /* a corner of the patch */
    zVec3DMul( &diff->d[0], side[0], &t[0] );
    zVec3DMul( &diff->d[1], side[1], &t[1] );
    if( side[0] == side[1] )
      _zNURBS3DClosestAddCornerNorm( work, &t[0], &t[1] );
    else
      _zNURBS3DClosestAddCornerNorm( work, &t[1], &t[0] );
    return;
  }
  zVec3DOuterProd( &diff->d[0], &diff->d[1], &t[0] );
  if( zVec3DNorm( &t[0] ) <= zTOL * zVec3DNorm( &diff->d[0] ) * zVec3DNorm( &diff->d[1] ) ) return;
  zVec3DCatDRC( &work->norm, ( side[0] == 0 && side[1] == 0 ? zPIx2 : zPI ) / zVec3DNorm( &t[0] ), &t[0] );
}

/* check if a closest point has already been found in the current patch, and register it otherwise. */
static bool _zNURBS3DClosestIsFound(_zNURBS3DClosestWork *work, const double x[], const _zNURBS3DDiff *diff)
{
  double *y;
  int i, k;

  for( i=0; i<work->num_found; i++ ){
    y = &work->found[2*i];
    for( k=0; k<2; k++ ) /* the parameter of a pole is arbitrary */
      if( !_zNURBS3DClosestIsPole( work, diff, k ) &&
          fabs( x[k] - y[k] ) > ZNURBS3D_CLOSEST_POS_TOL * ( work->hi[k] - work->lo[k] ) ) break;
    if( k == 2 ) return true;
  }
  y = &work->found[2*work->num_found++];
  y[0] = x[0];
  y[1] = x[1];
  return false;
}

/* update the side of the surface on which the original point is, where x is the parameters of a local
 * minimum in the current patch, d is the distance to it, and dmin is the minimum distance found so far. It
 * is initialized if d is less than dmin, and the inner product of the error vector and the pseudo-normal
 * vector by the patch is added if it is the same point. The error vector is computed for each, since
 * different points at the same distance might not be distinguished if they are close to each other. */
static void _zNURBS3DClosestUpdateSide(_zNURBS3DClosestWork *work, const double x[], double d, double dmin)
{
  _zNURBS3DDiff r;
  zVec3D e;

  if( d > dmin + zTOL * work->scale || !_zNURBS3DClosestDiff( work, x, 1, &r ) ) return;
  if( d < dmin - zTOL * work->scale ){
    zVec3DCopy( &r.s, &work->cp );
    work->side = 0;
    work->num_found = 0;
  } else
  if( zVec3DDist( &r.s, &work->cp ) > ZNURBS3D_CLOSEST_POS_TOL * work->scale ) return;
  if( _zNURBS3DClosestIsFound( work, x, &r ) || !_zNURBS3DClosestPatchHasArea( work ) ) return;
  zVec3DZero( &work->norm );
  _zNURBS3DClosestAddNorm( work, x, &r );
  zVec3DSub( work->p, &r.s, &e );
  work->side += zVec3DInnerProd( &e, &work->norm );
}

/* find the closest point in the current patch by descending the distance from the local minima among
 * samples. f, u and v are updated if a closer point is found. If side is true, the side of the surface on
 * which the original point is is also updated. */
static void _zNURBS3DClosestInPatch(_zNURBS3DClosestWork *work, bool side, double *f, double *u, double *v)
{
  double x[2], fn;
  int i, j, k, n[2];

  work->num_found = 0;
  for( k=0; k<2; k++ ){
    n[k] = zNURBS3DOrder(work->nurbs,k) + 1;
    for( i=0; i<=work->div[k]; i++ )
      _zNURBS3DClosestBasis( work, k, work->lo[k]+(work->hi[k]-work->lo[k])*i/work->div[k], 0, work->sample[k]+n[k]*i );
  }
  for( i=0; i<=work->div[0]; i++ )
    for( j=0; j<=work->div[1]; j++ )
      work->dist[i*(work->div[1]+1)+j] = _zNURBS3DClosestSqrDist( work, work->sample[0]+n[0]*i, work->sample[1]+n[1]*j );
  for( i=0; i<=work->div[0]; i++ )
    for( j=0; j<=work->div[1]; j++ ){
      if( !_zNURBS3DClosestSampleIsMin( work, i, j ) ) continue;
      x[0] = work->lo[0] + ( work->hi[0] - work->lo[0] ) * i / work->div[0];
      x[1] = work->lo[1] + ( work->hi[1] - work->lo[1] ) * j / work->div[1];
      fn = _zNURBS3DClosestDescent( work, x, work->dist[i*(work->div[1]+1)+j] );
      if( side ) _zNURBS3DClosestUpdateSide( work, x, sqrt( fn ), sqrt( *f ) );
      if( fn < *f ){
        *f = fn;
        *u = x[0];
        *v = x[1];
      }
    }
}

/* closest point of a 3D point on a NURBS surface.
 * If is_inside is not the null pointer, whether the point is on the opposite side of the pseudo-normal
 * vector at the closest point is stored in it. The closest point can be shared by multiple patches at an
 * edge or a vertex, which are not necessarily adjacent to each other in the space of the parameters. Hence,
 * all the patches at the same distance are examined in this case. */
static double _zNURBS3DClosest(const zNURBS3D *nurbs, const zVec3D *p, zVec3D *nn, double *u, double *v, bool *is_inside)
{
  _zNURBS3DClosestWork work;
  double utmp, vtmp, f = HUGE_VAL;

  if( !u ) u = &utmp;
  if( !v ) v = &vtmp;
  if( _zNURBS3DIsEmpty( nurbs ) ) return HUGE_VAL;
  *u = 0.5 * ( zNURBS3DKnotS(nurbs,0) + zNURBS3DKnotE(nurbs,0) );
  *v = 0.5 * ( zNURBS3DKnotS(nurbs,1) + zNURBS3DKnotE(nurbs,1) );
  if( !_zNURBS3DClosestWorkCreate( &work, nurbs, p ) ) return HUGE_VAL;
  while( work.num > 0 && ( work.heap[0].d < f || ( is_inside && sqrt( work.heap[0].d ) <= sqrt( f ) + zTOL * work.scale ) ) ){
    _zNURBS3DClosestPopPatch( &work );
    _zNURBS3DClosestInPatch( &work, is_inside != NULL, &f, u, v );
  }
  if( is_inside ) *is_inside = work.side < 0;
  _zNURBS3DClosestWorkDestroy( &work );
  if( !zNURBS3DVec( nurbs, *u, *v, nn ) ) return HUGE_VAL;
  return zVec3DDist( p, nn );
}

/* closest point of a 3D point on a NURBS surface. */
double zNURBS3DClosest(const zNURBS3D *nurbs, const zVec3D *p, zVec3D *nn, double *u, double *v)
{
  return _zNURBS3DClosest( nurbs, p, nn, u, v, NULL );
}

/* distance from a 3D point to a NURBS surface. */
double zNURBS3DDistFromPoint(const zNURBS3D *nurbs, const zVec3D *p)
{
  zVec3D cp;
  return zNURBS3DClosest( nurbs, p, &cp, NULL, NULL );
}

/* signed distance from a 3D point to a NURBS surface. */
double zNURBS3DSignedDistFromPoint(const zNURBS3D *nurbs, const zVec3D *p)
{
  zVec3D cp;
  double d;
  bool is_inside;

  if( ( d = _zNURBS3DClosest( nurbs, p, &cp, NULL, NULL, &is_inside ) ) == HUGE_VAL ) return d;
  return is_inside ? -d : d;
}

/* check if a 3D point is inside of a NURBS surface. */
bool zNURBS3DPointIsInside(const zNURBS3D *nurbs, const zVec3D *p, double margin)
{
  return zNURBS3DSignedDistFromPoint( nurbs, p ) < margin;
}

/* a vertex projected onto an axis */
typedef struct{
  double s;
  int id;
} _zNURBS3DVertProj;

/* compare projected vertices. */
static int _zNURBS3DVertProjCmp(const void *v1, const void *v2)
{
  double s1, s2;

  s1 = ((const _zNURBS3DVertProj*)v1)->s;
  s2 = ((const _zNURBS3DVertProj*)v2)->s;
  if( s1 < s2 ) return -1;
  if( s1 > s2 ) return 1;
  return ((const _zNURBS3DVertProj*)v1)->id - ((const _zNURBS3DVertProj*)v2)->id;
}

/* merge vertices at the same position, which appear at poles and seams of a surface.
 * The distinct vertices are packed at the head of vert in the original order. The new identifier of the
 * i-th vertex is stored in id[i].
 * The vertices are sorted by their projections onto an axis, so that only those with close projections
 * have to be compared. The axis is not aligned with edges of typical shapes in order to avoid that a lot
 * of vertices are projected onto the same point.
 * The number of distinct vertices is returned. If it fails to allocate memory, -1 is returned. */
static int _zNURBS3DMergeVert(zVec3D vert[], int n, int id[])
{
  const double ax = 0.4871903, ay = 0.6128317, az = 0.6221569; /* almost unit */
  _zNURBS3DVertProj *proj;
  double tol = 0;
  int i, j, k, count = 0;

  if( !( proj = zAlloc( _zNURBS3DVertProj, n ) ) ){
    ZALLOCERROR();
    return -1;
  }
  for( i=0; i<n; i++ ){
    proj[i].s = ax * vert[i].c.x + ay * vert[i].c.y + az * vert[i].c.z;
    proj[i].id = i;
    id[i] = -1;
    for( k=0; k<3; k++ )
      if( fabs( vert[i].e[k] ) > tol ) tol = fabs( vert[i].e[k] );
  }
  tol *= zTOL;
  qsort( proj, n, sizeof(_zNURBS3DVertProj), _zNURBS3DVertProjCmp );
  /* id is temporarily the original identifier of the representative of vertices at the same position */
  for( i=0; i<n; i++ ){
    if( id[proj[i].id] >= 0 ) continue;
    for( j=i; j<n && proj[j].s - proj[i].s <= 2*tol; j++ )
      if( id[proj[j].id] < 0 && zVec3DDist( &vert[proj[i].id], &vert[proj[j].id] ) <= tol )
        id[proj[j].id] = proj[i].id;
  }
  /* renumber vertices in the original order, where proj is reused to store new identifiers */
  for( i=0; i<n; i++ ) proj[i].id = -1;
  for( i=0; i<n; i++ ){
    if( proj[id[i]].id < 0 ){
      proj[id[i]].id = count;
      if( count != i ) zVec3DCopy( &vert[i], &vert[count] );
      count++;
    }
    id[i] = proj[id[i]].id;
  }
  free( proj );
  return count;
}

/* add a face to a polyhedron, if its vertices are different from each other. If ph is the null pointer,
 * only the number of faces is counted. */
static void _zNURBS3DAddFace(zPH3D *ph, int *num, int v1, int v2, int v3)
{
  if( v1 == v2 || v2 == v3 || v3 == v1 ) return;
  if( ph )
    zTri3DCreate( zPH3DFace(ph,*num), zPH3DVert(ph,v1), zPH3DVert(ph,v2), zPH3DVert(ph,v3) );
  (*num)++;
}

/* add faces of all patches of a sliced NURBS surface to a polyhedron. The number of faces is returned. */
static int _zNURBS3DAddFaceAll(const zNURBS3D *nurbs, const int id[], zPH3D *ph)
{
  const int *id2;
  int i, j, num = 0;

  for( i=0; i<zNURBS3DSlice(nurbs,0); i++, id=id2 ){
    id2 = id + zNURBS3DSlice(nurbs,1) + 1;
    for( j=0; j<zNURBS3DSlice(nurbs,1); j++ ){
      _zNURBS3DAddFace( ph, &num, id[j], id2[j], id2[j+1] );
      _zNURBS3DAddFace( ph, &num, id[j], id2[j+1], id[j+1] );
    }
  }
  return num;
}

/* convert NURBS surface to a polyhedron. */
zPH3D *zNURBS3DToPH(const zNURBS3D *nurbs, zPH3D *ph)
{
  zVec3D *vert;
  int *id;
  int i, j, k, n;
  double u;
  zPH3D *ret = NULL;

  zPH3DInit( ph );
  if( _zNURBS3DIsEmpty( nurbs ) ){
    ZRUNERROR( ZEO_ERR_NURBS_EMPTY );
    return NULL;
  }
  n = ( zNURBS3DSlice(nurbs,0) + 1 ) * ( zNURBS3DSlice(nurbs,1) + 1 );
  vert = zAlloc( zVec3D, n );
  id = zAlloc( int, n );
  if( !vert || !id ){
    ZALLOCERROR();
    goto TERMINATE;
  }
  for( k=0, i=0; i<=zNURBS3DSlice(nurbs,0); i++ ){
    u = zNURBS3DKnotSlice( nurbs, 0, i );
    for( j=0; j<=zNURBS3DSlice(nurbs,1); j++ )
      if( !zNURBS3DVec( nurbs, u, zNURBS3DKnotSlice(nurbs,1,j), &vert[k++] ) ){
        ZRUNERROR( ZEO_ERR_NURBS_INVALID_WEIGHT );
        goto TERMINATE;
      }
  }
  if( ( n = _zNURBS3DMergeVert( vert, n, id ) ) < 0 ||
      !zPH3DAlloc( ph, n, _zNURBS3DAddFaceAll( nurbs, id, NULL ) ) ) goto TERMINATE;
  for( i=0; i<n; i++ )
    zVec3DCopy( &vert[i], zPH3DVert(ph,i) );
  _zNURBS3DAddFaceAll( nurbs, id, ph );
  ret = ph;

 TERMINATE:
  free( vert );
  free( id );
  return ret;
}

/* create a NURBS surface by revolving a profile elliptically. */
zNURBS3D *zNURBS3DCreateRevolution(zNURBS3D *nurbs, const zVec3D *center, const zVec3D *ax, const zVec3D *ay, const zVec3D *az, const double r[], const double z[], const double w[], int n, int order, const double knot[])
{
  /* a unit circle */
  const double cx[] = { 1, 1, 0,-1,-1,-1, 0, 1, 1 };
  const double cy[] = { 0, 1, 1, 1, 0,-1,-1,-1, 0 };
  const double cknot[] = { 0, 0, 0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1, 1, 1 };
  zVec3D *cp;
  int i, j;

  if( !zNURBS3DAlloc( nurbs, 9, n, 2, order ) ) return NULL;
  for( i=0; i<9; i++ )
    for( j=0; j<n; j++ ){
      cp = zNURBS3DCP(nurbs,i,j);
      zVec3DCat( center, r[j]*cx[i], ax, cp );
      zVec3DCatDRC( cp, r[j]*cy[i], ay );
      zVec3DCatDRC( cp, z[j], az );
      zNURBS3DSetWeight( nurbs, i, j, ( zIsEven(i) ? 1.0 : 1.0/sqrt(2) ) * ( w ? w[j] : 1.0 ) );
    }
  for( i=0; i<zNURBS3DKnotNum(nurbs,0); i++ )
    zNURBS3DSetKnot( nurbs, 0, i, cknot[i] );
  if( knot )
    for( i=0; i<zNURBS3DKnotNum(nurbs,1); i++ )
      zNURBS3DSetKnot( nurbs, 1, i, knot[i] );
  return nurbs;
}

/* create a NURBS surface that represents a torus. */
zNURBS3D *zNURBS3DCreateTorus(zNURBS3D *nurbs, const zVec3D *center, const zVec3D *ax, const zVec3D *ay, const zVec3D *az, double rring, double rsection)
{
  const double knot[] = { 0, 0, 0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1, 1, 1 };
  double r[9], z[9], w[9];
  int j;

  for( j=0; j<9; j++ ){
    r[j] = rring + ( j == 2 || j == 6 ? 0 : j >= 3 && j <= 5 ? -rsection : rsection );
    z[j] = j % 4 == 0 ? 0 : j < 4 ? rsection : -rsection;
    w[j] = zIsEven(j) ? 1.0 : 1.0/sqrt(2);
  }
  return zNURBS3DCreateRevolution( nurbs, center, ax, ay, az, r, z, w, 9, 2, knot );
}

/* parse ZTK format */

static zVec _zNURBS3DKnotFromZTK(zNURBS3D *nurbs, int id, ZTK *ztk)
{
  if( nurbs->param[id].knot ){
    ZRUNWARN( ZEO_ERR_NURBS_KNOTALREADY );
    zVecFree( nurbs->param[id].knot );
  }
  return ( nurbs->param[id].knot = zVecFromZTK( ztk ) );
}

static void *_zNURBS3DUKnotFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  return _zNURBS3DKnotFromZTK( (zNURBS3D *)obj, 0, ztk ) ? obj : NULL;
}
static void *_zNURBS3DVKnotFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  return _zNURBS3DKnotFromZTK( (zNURBS3D *)obj, 1, ztk ) ? obj : NULL;
}
static void *_zNURBS3DSliceFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  zNURBS3DSlice((zNURBS3D*)obj,0) = ZTKInt( ztk );
  zNURBS3DSlice((zNURBS3D*)obj,1) = ZTKInt( ztk );
  return obj;
}
static void *_zNURBS3DSizeFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  int size1, size2;
  if( zNURBS3DCPNum((zNURBS3D*)obj,0) > 0 || zNURBS3DCPNum((zNURBS3D*)obj,1) > 0 ){
    ZRUNWARN( ZEO_ERR_NURBS_CPALREADY );
    zArray2Free( &((zNURBS3D*)obj)->cpnet );
  }
  size1 = ZTKInt( ztk );
  size2 = ZTKInt( ztk );
  zArray2Alloc( &((zNURBS3D*)obj)->cpnet, zNURBS3DCPCell, size1, size2 );
  return zArray2RowSize(&((zNURBS3D*)obj)->cpnet) == size1 &&
         zArray2ColSize(&((zNURBS3D*)obj)->cpnet) == size2 ? obj : NULL;
}
static void *_zNURBS3DCPFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  int j, k;
  j = ZTKInt( ztk );
  k = ZTKInt( ztk );
  if( !zArray2PosIsValid( &((zNURBS3D*)obj)->cpnet, j, k ) ){
    ZRUNERROR( ZEO_ERR_NURBS_INVALID_CP );
    return NULL;
  }
  zNURBS3DSetWeight( ((zNURBS3D*)obj), j, k, ZTKDouble(ztk) );
  zVec3DFromZTK( zNURBS3DCP(((zNURBS3D*)obj),j,k), ztk );
  return obj;
}

static bool _zNURBS3DUKnotFPrint(FILE *fp, int i, const void *obj){
  if( zVecSize(((zNURBS3D*)obj)->param[0].knot) <= 0 ) return false;
  zVecFPrint( fp, ((zNURBS3D*)obj)->param[0].knot );
  return true;
}
static bool _zNURBS3DVKnotFPrint(FILE *fp, int i, const void *obj){
  if( zVecSize(((zNURBS3D*)obj)->param[1].knot) <= 0 ) return false;
  zVecFPrint( fp, ((zNURBS3D*)obj)->param[1].knot );
  return true;
}
static bool _zNURBS3DSliceFPrint(FILE *fp, int i, const void *obj){
  fprintf( fp, "%d %d\n", zNURBS3DSlice((zNURBS3D*)obj,0), zNURBS3DSlice((zNURBS3D*)obj,1) );
  return true;
}
static bool _zNURBS3DSizeFPrint(FILE *fp, int i, const void *obj){
  fprintf( fp, "%d %d\n", zNURBS3DCPNum((zNURBS3D*)obj,0), zNURBS3DCPNum((zNURBS3D*)obj,1) );
  return true;
}

static const ZTKPrp __ztk_prp_nurbs[] = {
  { ZTK_KEY_ZEO_NURBS_UKNOT, 1, _zNURBS3DUKnotFromZTK, _zNURBS3DUKnotFPrint },
  { ZTK_KEY_ZEO_NURBS_VKNOT, 1, _zNURBS3DVKnotFromZTK, _zNURBS3DVKnotFPrint },
  { ZTK_KEY_ZEO_NURBS_SIZE,  1, _zNURBS3DSizeFromZTK, _zNURBS3DSizeFPrint },
  { ZTK_KEY_ZEO_NURBS_CP,   -1, _zNURBS3DCPFromZTK, NULL },
  { ZTK_KEY_ZEO_NURBS_SLICE, 1, _zNURBS3DSliceFromZTK, _zNURBS3DSliceFPrint },
};

/* determine the order of a 3D NURBS in an axis from the numbers of knots and control points.
 * The order can be zero only if there is only one control point in the axis, namely, for a curve. */
static bool _zNURBS3DFindOrder(zNURBS3D *nurbs, int i)
{
  int order;

  order = zNURBS3DKnotNum(nurbs,i) - zNURBS3DCPNum(nurbs,i) - 1;
  if( order >= zNURBS3DCPNum(nurbs,i) || order < ( zNURBS3DCPNum(nurbs,i) == 1 ? 0 : 1 ) ){
    ZRUNERROR( ZEO_ERR_NURBS_INVALID_ORDER );
    return false;
  }
  zNURBS3DOrder(nurbs,i) = order;
  return true;
}

/* read a 3D NURBS from a ZTK format processor. */
zNURBS3D *zNURBS3DFromZTK(zNURBS3D *nurbs, ZTK *ztk)
{
  zNURBS3DInit( nurbs );
  zNURBS3DSetSlice( nurbs, ZM_BSPLINE_DEFAULT_SLICE, ZM_BSPLINE_DEFAULT_SLICE );
  if( !_ZTKEvalKey( nurbs, NULL, ztk, __ztk_prp_nurbs ) ) goto ZNURBS3D_FROMZTK_ERROR;
  if( _zNURBS3DIsEmpty( nurbs ) ){
    ZRUNERROR( ZEO_ERR_NURBS_EMPTY );
    goto ZNURBS3D_FROMZTK_ERROR;
  }
  if( _zNURBS3DFindOrder( nurbs, 0 ) && _zNURBS3DFindOrder( nurbs, 1 ) ) return nurbs;

 ZNURBS3D_FROMZTK_ERROR:
  zNURBS3DDestroy( nurbs );
  return NULL;
}

/* print out a 3D NURBS to a file. */
void zNURBS3DFPrintZTK(FILE *fp, const zNURBS3D *nurbs)
{
  int i, j;

  _ZTKPrpKeyFPrint( fp, (void*)nurbs, __ztk_prp_nurbs );
  for( i=0; i<zNURBS3DCPNum(nurbs,0); i++ )
    for( j=0; j<zNURBS3DCPNum(nurbs,1); j++ ){
      fprintf( fp, "%s: %d %d %.12g ", ZTK_KEY_ZEO_NURBS_CP, i, j, zNURBS3DWeight(nurbs,i,j) );
      zVec3DFPrint( fp, zNURBS3DCP(nurbs,i,j) );
    }
}

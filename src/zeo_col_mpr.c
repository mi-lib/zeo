/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_col_mpr - collision checking: Minkowski Portal Refinement algorithm.
 */

#include <zeo/zeo_col.h>

typedef struct{
  zVec3D v;  /* support point in Minkowski's sum */
  zVec3D v1; /* vertex on object 1 corresponding to the support map */
  zVec3D v2; /* vertex on object 2 corresponding to the support map */
} zMPRSlot;

#define _zMPRSlotCopy(src,dest) zCopy( zMPRSlot, src, dest )

typedef struct{
  int n;            /* number of active slots */
  zMPRSlot slot[4]; /* slots of simplex */
  double r2;        /* squared size of the problem */
} zMPRSimplex;

/* The tolerance in length is ZEO_COL_RTOL times the size of the problem, namely, the maximum norm of
 * the support points and the corresponding vertices, in the same way with the GJK algorithm. Two
 * convex hulls touching each other within the tolerance are regarded to be in collision. */
#define _zMPRTol(simplex) ( ZEO_COL_RTOL * sqrt( (simplex)->r2 ) )

/* maximum number of iterations, which is a safety guard against an infinite loop. */
#define ZEO_MPR_MAX_ITER ZM_MAX_ITER_NUM

/* update the squared size of the problem with a new slot. */
static void _zMPRUpdateSqrSize(zMPRSimplex *simplex, const zMPRSlot *s)
{
  double l2;

  if( ( l2 = _zVec3DSqrNorm( &s->v ) ) > simplex->r2 ) simplex->r2 = l2;
  if( ( l2 = _zVec3DSqrNorm( &s->v1 ) ) > simplex->r2 ) simplex->r2 = l2;
  if( ( l2 = _zVec3DSqrNorm( &s->v2 ) ) > simplex->r2 ) simplex->r2 = l2;
}

/* support map of Minkowski difference. */
static zVec3D *_zMPRSupportMap(zMPRSimplex *simplex, zMPRSlot *s, zVec3DData *data1, zVec3DData *data2, zVec3D *v)
{
  zVec3D nv;

  _zVec3DRev( v, &nv );
  zVec3DCopy( zVec3DDataSupportMap( data1,   v ), &s->v1 );
  zVec3DCopy( zVec3DDataSupportMap( data2, &nv ), &s->v2 );
  _zVec3DSub( &s->v1, &s->v2, &s->v );
  _zMPRUpdateSqrSize( simplex, s );
  return &s->v;
}

/* original Minkowski portal of sets of points. */
static zVec3D *_zMPROrigin(zMPRSlot *center, zVec3DData *data1, zVec3DData *data2)
{
  zVec3DDataBarycenter( data1, &center->v1 );
  zVec3DDataBarycenter( data2, &center->v2 );
  _zVec3DSub( &center->v1, &center->v2, &center->v );
  return &center->v;
}

/* direction vector of with respect to two relative support maps of a simplex. */
static zVec3D *_zMPRSimplexDir(zMPRSimplex *s, int i0, int i1, int i2, zVec3D *dir)
{
  zVec3D d1, d2;

  zVec3DSub( &s->slot[i1].v, &s->slot[i0].v, &d1 );
  zVec3DSub( &s->slot[i2].v, &s->slot[i0].v, &d2 );
  _zVec3DOuterProd( &d1, &d2, dir );
  zVec3DNormalizeNCDRC( dir );
  return dir;
}

/* ratio of the bias of the center to the tolerance */
#define ZEO_MPR_BIAS 10

enum{
  ZEO_MPR_PORTAL_OUTSIDE = -1,
  ZEO_MPR_PORTAL_TO_REFINE = 0,
  ZEO_MPR_PORTAL_AT_POINT = 1,
  ZEO_MPR_PORTAL_ON_SEG = 2,
  ZEO_MPR_PORTAL_ON_PLANE = 3 /* the Minkowski difference is flat */
};

/* check if the origin is outside of a plane through three points p0, p1 and p2 farther than the
 * tolerance, where the outer side is that to which (p1-p0)x(p2-p0) is directed. The signed distance of
 * the origin from the plane is -p0.(p1xp2)/|(p1-p0)x(p2-p0)|. */
static bool _zMPRIsOutside(const zVec3D *p0, const zVec3D *p1, const zVec3D *p2, double tol)
{
  zVec3D d1, d2, n;

  _zVec3DSub( p1, p0, &d1 );
  _zVec3DSub( p2, p0, &d2 );
  _zVec3DOuterProd( &d1, &d2, &n );
  return zVec3DGrassmannProd( p0, p1, p2 ) < -tol * _zVec3DNorm( &n );
}

/* check if the Minkowski difference is flat, and is on a plane passing the origin.
 * norm is a unit vector along the outer product of p1 and p2, and h is the height of the Minkowski
 * difference from the center in the direction of norm. If p1 and p2 are almost parallel, the rounding
 * error of norm is magnified, and h is not reliable. In such a case, norm is recomputed from the two
 * points of the Minkowski difference that are the farthest from each other in the direction
 * perpendicular to the line through vertices 0 and 1. */
static bool _zMPRIsFlat(zMPRSimplex *portal, zVec3DData *data1, zVec3DData *data2, const zVec3D *p1, const zVec3D *p2, double h, zVec3D *norm)
{
  zMPRSlot s1, s2;
  zVec3D d, e, n;
  double l;

  zVec3DOuterProd( p1, p2, &n );
  l = _zMax( _zVec3DNorm( p1 ), _zVec3DNorm( p2 ) );
  /* h is larger than the possible rounding error. */
  if( h * _zVec3DNorm( &n ) > _zMPRTol(portal) * l * sqrt( portal->r2 ) ) return false;
  _zVec3DSub( &portal->slot[1].v, &portal->slot[0].v, &d );
  zVec3DOuterProd( norm, &d, &e );
  zVec3DNormalizeNCDRC( &e );
  _zMPRSupportMap( portal, &s1, data1, data2, &e );
  _zMPRSupportMap( portal, &s2, data1, data2, zVec3DRev( &e, &n ) );
  _zVec3DSub( &s1.v, &s2.v, &n );
  if( zVec3DInnerProd( &n, &e ) > _zMPRTol(portal) )
    zVec3DOuterProd( &n, &d, norm );
  else /* The Minkowski difference looks like a segment. norm is corrected to be perpendicular to it. */
    zVec3DOuterProd( &d, &e, norm );
  zVec3DNormalizeNCDRC( norm );
  l = zVec3DInnerProd( &portal->slot[0].v, norm );
  if( fabs( l ) > _zMPRTol(portal) ) return false;
  _zMPRSupportMap( portal, &s1, data1, data2, norm );
  if( zVec3DInnerProd( &s1.v, norm ) - l > _zMPRTol(portal) ) return false;
  _zMPRSupportMap( portal, &s2, data1, data2, zVec3DRev( norm, &n ) );
  return l - zVec3DInnerProd( &s2.v, norm ) <= _zMPRTol(portal);
}

/* find a portal in a flat Minkowski difference, which is a segment (v1,v2) crossed by the half line
 * from the center v0 through the origin, and check if the origin is inside of the triangle (v0,v1,v2).
 * norm is the unit normal vector of the plane that contains the Minkowski difference and the origin. */
static int _zMPRFindPortalFlat(zMPRSimplex *portal, zVec3DData *data1, zVec3DData *data2, const zVec3D *norm)
{
  zVec3D side, e, dir;
  zMPRSlot s;
  double d;
  int iter;

  zVec3DOuterProd( norm, &portal->slot[0].v, &side );
  if( zVec3DInnerProd( &portal->slot[1].v, &side ) > 0 ) _zVec3DRevDRC( &side );
  zVec3DNormalizeNCDRC( &side );
  _zMPRSupportMap( portal, &portal->slot[2], data1, data2, &side );
  /* the Minkowski difference is a segment, and the origin is not on it. */
  if( zVec3DInnerProd( &portal->slot[2].v, &side ) <= _zMPRTol(portal) ) return ZEO_MPR_PORTAL_OUTSIDE;
  for( iter=0; iter<ZEO_MPR_MAX_ITER; iter++ ){
    _zVec3DSub( &portal->slot[2].v, &portal->slot[1].v, &e );
    zVec3DOuterProd( &e, norm, &dir );
    if( zVec3DInnerProd( &dir, &portal->slot[0].v ) > 0 ) _zVec3DRevDRC( &dir );
    zVec3DNormalizeNCDRC( &dir );
    d = zVec3DInnerProd( &portal->slot[1].v, &dir );
    if( d >= -_zMPRTol(portal) ){
      portal->n = 3;
      return ZEO_MPR_PORTAL_ON_PLANE;
    }
    _zMPRSupportMap( portal, &s, data1, data2, &dir );
    if( zVec3DInnerProd( &s.v, &dir ) - d <= _zMPRTol(portal) ) break;
    if( zVec3DInnerProd( &s.v, &side ) > 0 )
      _zMPRSlotCopy( &s, &portal->slot[2] );
    else
      _zMPRSlotCopy( &s, &portal->slot[1] );
  }
  return ZEO_MPR_PORTAL_OUTSIDE;
}

/* find Minkowski portal. */
static int _zMPRFindPortal(zMPRSimplex *portal, zVec3DData *data1, zVec3DData *data2)
{
  zVec3D center, bias, dir, norm, d, e;
  zMPRSlot tmp;
  int iter;
  bool biased;

  /* vertex 0: the center of portal */
  portal->r2 = 0;
  _zMPROrigin( &portal->slot[0], data1, data2 );
  _zMPRUpdateSqrSize( portal, &portal->slot[0] );
  portal->n = 1;
  zVec3DCopy( &portal->slot[0].v, &center );
  if( ( biased = _zVec3DSqrNorm( &center ) <= zSqr( _zMPRTol(portal) ) ) ){
    /* intersecting case: the center is slightly biased in order to compute penetration depth. */
    zVec3DCreate( &dir, 1, 0, 0 );
    _zMPRSupportMap( portal, &tmp, data1, data2, &dir ); /* to find the size of the problem */
    if( portal->r2 == 0 ) return ZEO_MPR_PORTAL_ON_PLANE; /* all points are at the origin */
    portal->slot[0].v.e[0] += ZEO_MPR_BIAS * _zMPRTol(portal);
  }

  /* vertex 1 = support in direction to origin */
  zVec3DNormalizeNCDRC( zVec3DRev( &portal->slot[0].v, &dir ) );
  _zMPRSupportMap( portal, &portal->slot[1], data1, data2, &dir );
  portal->n = 2;
  if( zVec3DInnerProd( &portal->slot[1].v, &dir ) < -_zMPRTol(portal) ) return ZEO_MPR_PORTAL_OUTSIDE;

  /* vertex 2 */
  zVec3DOuterProd( &portal->slot[1].v, &portal->slot[0].v, &dir );
  _zVec3DSub( &portal->slot[1].v, &portal->slot[0].v, &d );
  /* the distance between the origin and the line through vertices 0 and 1 is |v1 x v0| / |v1 - v0|. */
  if( _zVec3DSqrNorm( &dir ) <= zSqr( _zMPRTol(portal) ) * _zVec3DSqrNorm( &d ) ) /* origin lies at vertex 1 or between vertices 0 and 1. */
    return _zVec3DSqrNorm( &portal->slot[1].v ) <= zSqr( _zMPRTol(portal) ) ? ZEO_MPR_PORTAL_AT_POINT : ZEO_MPR_PORTAL_ON_SEG;
  zVec3DNormalizeNCDRC( &dir );
  _zMPRSupportMap( portal, &portal->slot[2], data1, data2, &dir );
  portal->n = 3;
  /* the center is inside of the Minkowski difference and is on the plane through the origin and
   * vertices 0 and 1. Hence, the Minkowski difference is flat if it does not stick out of the plane. */
  if( biased ){ /* the plane is found from the original center, since the biased one can be out of it. */
    if( zVec3DInnerProd( &portal->slot[2].v, &dir ) <= _zMPRTol(portal) ) return ZEO_MPR_PORTAL_ON_PLANE;
    zVec3DCopy( &portal->slot[0].v, &bias );
    zVec3DCopy( &center, &portal->slot[0].v );
    _zVec3DSub( &portal->slot[1].v, &center, &d );
    _zVec3DSub( &portal->slot[2].v, &center, &e );
    zVec3DOuterProd( &d, &e, &dir );
    zVec3DNormalizeNCDRC( &dir );
    _zMPRSupportMap( portal, &tmp, data1, data2, &dir );
    if( _zMPRIsFlat( portal, data1, data2, &d, &e, zVec3DInnerProd(&tmp.v,&dir)-zVec3DInnerProd(&center,&dir), &dir ) )
      return ZEO_MPR_PORTAL_ON_PLANE;
    zVec3DCopy( &bias, &portal->slot[0].v );
  } else
  if( _zMPRIsFlat( portal, data1, data2, &portal->slot[1].v, &portal->slot[0].v, zVec3DInnerProd(&portal->slot[2].v,&dir), &dir ) )
    return _zMPRFindPortalFlat( portal, data1, data2, &dir );

  /* vertex 3 */
  _zMPRSimplexDir( portal, 0, 1, 2, &dir );
  if( zVec3DInnerProd( &dir, &portal->slot[0].v ) > 0 ){
    /* swap slot[1] and slot[2] in order to form portal faces outward */
    _zMPRSlotCopy( &portal->slot[1], &tmp );
    _zMPRSlotCopy( &portal->slot[2], &portal->slot[1] );
    _zMPRSlotCopy( &tmp, &portal->slot[2] );
    _zVec3DRevDRC( &dir );
  }
  for( iter=0; iter<ZEO_MPR_MAX_ITER; iter++ ){
    _zMPRSupportMap( portal, &portal->slot[3], data1, data2, &dir );
    if( zVec3DInnerProd( &portal->slot[3].v, &dir ) < -_zMPRTol(portal) ) return ZEO_MPR_PORTAL_OUTSIDE;
    if( !biased ){
      _zVec3DSub( &portal->slot[1].v, &portal->slot[0].v, &d );
      _zVec3DSub( &portal->slot[2].v, &portal->slot[0].v, &e );
      zVec3DCopy( &dir, &norm );
      if( _zMPRIsFlat( portal, data1, data2, &d, &e, zVec3DInnerProd(&portal->slot[3].v,&dir)-zVec3DInnerProd(&portal->slot[0].v,&dir), &norm ) )
        return _zMPRFindPortalFlat( portal, data1, data2, &norm );
    }
    /* test if origin is outside of (v1, v0, v3) - set v3 for v2 and continue */
    if( _zMPRIsOutside( &portal->slot[0].v, &portal->slot[1].v, &portal->slot[3].v, _zMPRTol(portal) ) ){
      _zMPRSlotCopy( &portal->slot[3], &portal->slot[2] );
      _zMPRSimplexDir( portal, 0, 1, 2, &dir );
    } else
    /* test if origin is outside of (v3, v0, v2) - set v3 for v1 and continue */
    if( _zMPRIsOutside( &portal->slot[0].v, &portal->slot[3].v, &portal->slot[2].v, _zMPRTol(portal) ) ){
      _zMPRSlotCopy( &portal->slot[3], &portal->slot[1] );
      _zMPRSimplexDir( portal, 0, 1, 2, &dir );
    } else{
      portal->n = 4;
      return ZEO_MPR_PORTAL_TO_REFINE;
    }
  }
  return ZEO_MPR_PORTAL_OUTSIDE;
}

/* direction vector of Minkowski portal. */
static zVec3D *_zMPRPortalDir(zMPRSimplex* portal, zVec3D* dir)
{
  _zMPRSimplexDir( portal, 1, 2, 3, dir );
  return dir;
}

/* check if Minkowski portal can no longer expanded. The three vertices of the portal are on the same plane
 * perpendicular to dir in theory. If the portal is a sliver, the rounding error of dir can be magnified,
 * so that it is sufficient that the support point does not go beyond any one of them. */
static bool _zMPRPortalIsReached(zMPRSimplex *portal, zMPRSlot *s, zVec3D *dir)
{
  double r;

  r = _zVec3DInnerProd( &s->v, dir );
  return r - zVec3DInnerProd( &portal->slot[1].v, dir ) <= _zMPRTol(portal) ||
         r - zVec3DInnerProd( &portal->slot[2].v, dir ) <= _zMPRTol(portal) ||
         r - zVec3DInnerProd( &portal->slot[3].v, dir ) <= _zMPRTol(portal);
}

/* expand Minkowski portal. */
static zMPRSlot *_zMPRExpandPortal(zMPRSimplex* portal, zMPRSlot *s)
{
  zVec3D d;

  zVec3DOuterProd( &s->v, &portal->slot[0].v, &d );
  if( zVec3DInnerProd( &portal->slot[1].v, &d ) > 0 )
    return zVec3DInnerProd( &portal->slot[2].v, &d ) > 0 ?
      _zMPRSlotCopy( s, &portal->slot[1] ) : _zMPRSlotCopy( s, &portal->slot[3] );
  return zVec3DInnerProd( &portal->slot[3].v, &d ) > 0 ?
    _zMPRSlotCopy( s, &portal->slot[2] ) : _zMPRSlotCopy( s, &portal->slot[1] );
}

/* refine Minkowski portal. */
static bool _zMPRRefinePortal(zMPRSimplex* portal, zVec3DData *data1, zVec3DData *data2)
{
  zVec3D dir;
  zMPRSlot s;
  int iter;

  for( iter=0; iter<ZEO_MPR_MAX_ITER; iter++ ){
    /* compute outward direction of portal */
    _zMPRPortalDir( portal, &dir );
    /* test if origin is inside of portal */
    if( zVec3DInnerProd( &portal->slot[1].v, &dir ) >= -_zMPRTol(portal) ) return true;
    /* next support point */
    _zMPRSupportMap( portal, &s, data1, data2, &dir );
    /* test if portal can be expanded toward origin. */
    if( zVec3DInnerProd( &s.v, &dir ) < -_zMPRTol(portal) ||
        _zMPRPortalIsReached( portal, &s, &dir ) ) return false;
    _zMPRExpandPortal( portal, &s );
  }
  return false;
}

/* set the origin of Minkowski portal for the barycenter of a tetrahedral simplex. */
static void _zMPRDepthPair(zMPRSimplex* portal, zVec3D *pos)
{
  zVec3D dir, d1, d2, n;
  size_t i;
  double b[4], sum;
  zVec3D p1, p2;

  _zMPRPortalDir( portal, &dir );
  _zVec3DSub( &portal->slot[2].v, &portal->slot[1].v, &d1 );
  _zVec3DSub( &portal->slot[3].v, &portal->slot[1].v, &d2 );
  _zVec3DOuterProd( &d1, &d2, &n );
  b[0] = zVec3DGrassmannProd( &portal->slot[3].v, &portal->slot[1].v, &portal->slot[2].v );
  b[1] = zVec3DGrassmannProd( &portal->slot[0].v, &portal->slot[3].v, &portal->slot[2].v );
  b[2] = zVec3DGrassmannProd( &portal->slot[3].v, &portal->slot[0].v, &portal->slot[1].v );
  b[3] = zVec3DGrassmannProd( &portal->slot[0].v, &portal->slot[2].v, &portal->slot[1].v );
  /* the sum is six times the volume of the tetrahedron, which is compared with the area of the
   * portal, so that the tetrahedron is regarded as degenerate if the height is less than the tolerance. */
  if( ( sum = b[0] + b[1] + b[2] + b[3] ) <= _zMPRTol(portal) * _zVec3DNorm( &n ) ){ /* degenerated case */
    b[0] = 0.0;
    b[1] = zVec3DGrassmannProd( &dir, &portal->slot[2].v, &portal->slot[3].v );
    b[2] = zVec3DGrassmannProd( &dir, &portal->slot[3].v, &portal->slot[1].v );
    b[3] = zVec3DGrassmannProd( &dir, &portal->slot[1].v, &portal->slot[2].v );
    sum = b[1] + b[2] + b[3];
  }
  _zVec3DZero( &p1 );
  _zVec3DZero( &p2 );
  for( i=0; i<4; i++ ){
    zVec3DCatDRC( &p1, b[i], &portal->slot[i].v1 );
    zVec3DCatDRC( &p2, b[i], &portal->slot[i].v2 );
  }
  sum = 1.0 / sum;
  _zVec3DMulDRC( &p1, sum );
  _zVec3DMulDRC( &p2, sum );
  _zVec3DMid( &p1, &p2, pos );
}

/* point of contact in a flat Minkowski difference, where the origin is inside of the triangle of the
 * first three slots. The center is chosen if the triangle is not available. */
static void _zMPRFlatPos(zMPRSimplex *portal, zVec3D *pos)
{
  zVec3D e[3], m;
  double w[3], sum;
  int i;

  zVec3DMid( &portal->slot[0].v1, &portal->slot[0].v2, pos );
  if( _zVec3DSqrNorm( &portal->slot[0].v ) <= zSqr( 2 * ZEO_MPR_BIAS * _zMPRTol(portal) ) ) return;
  for( i=0; i<3; i++ )
    zVec3DOuterProd( &portal->slot[(i+1)%3].v, &portal->slot[(i+2)%3].v, &e[i] );
  zVec3DAdd( &e[0], &e[1], &m );
  zVec3DAddDRC( &m, &e[2] );
  for( sum=0, i=0; i<3; i++ )
    sum += ( w[i] = zVec3DInnerProd( &e[i], &m ) );
  if( sum <= 0 ) return;
  zVec3DZero( pos );
  for( i=0; i<3; i++ ){
    zVec3DMid( &portal->slot[i].v1, &portal->slot[i].v2, &m );
    zVec3DCatDRC( pos, w[i] / sum, &m );
  }
}

/* calculate distance of an extreme segment on Minkowski portal. */
static double _zMPRCalcSegDist(zVec3D *p0, zVec3D *p1, zVec3D *dir)
{
  double t;
  zVec3D d;

  _zVec3DSub( p1, p0, &d );
  t = -_zVec3DInnerProd( p0, &d ) / _zVec3DSqrNorm( &d );
  if( t < zTOL ){
    if( dir ) zVec3DCopy( p0, dir );
    return _zVec3DSqrNorm( p0 );
  }
  if( t > zTOL + 1 ){
    if( dir ) zVec3DCopy( p1, dir );
    return _zVec3DSqrNorm( p1 );
  }
  if( dir ){
    _zVec3DCat( p0, t, &d, dir );
    return _zVec3DSqrNorm( dir );
  }
  _zVec3DCat( p0, t, &d, &d );
  return _zVec3DSqrNorm( &d );
}

/* calculate penetration depth of colliding objects. */
static double _zMPRCalcDepth(zVec3D *p0, zVec3D *p1, zVec3D *p2, zVec3D *dir)
{
  zVec3D d1, d2, w2;
  double u1, u2, u3, v1, v2, v3, s, t, dist, d;

  _zVec3DSub( p1, p0, &d1 );
  _zVec3DSub( p2, p0, &d2 );

  u1 = _zVec3DSqrNorm( p0 );
  u2 = _zVec3DSqrNorm( &d1 );
  u3 = _zVec3DSqrNorm( &d2 );
  v1 = _zVec3DInnerProd( p0, &d1 );
  v2 = _zVec3DInnerProd( p0, &d2 );
  v3 = _zVec3DInnerProd( &d1, &d2 );

  s = ( v2 * v3 - u3 * v1 ) / ( u3 * u2 - v3 * v3 );
  t = (-s * v3 - v2 ) / u3;
  if( ( s > zTOL ) && ( s < zTOL + 1 ) && 
      ( t > zTOL ) && ( t < zTOL + 1 ) && 
      ( t + s < zTOL + 1 ) ){
    if( dir ){
      _zVec3DCat( p0, s, &d1, dir );
      _zVec3DCatDRC( dir, t, &d2 );
      return _zVec3DSqrNorm( dir );
    } else
      return u1 + s * s * u2 + t * t * u3 + 2 * ( s * t * v3 + s * v1 + t * v2 );
  }
  dist = _zMPRCalcSegDist( p0, p1, dir );
  if( ( d = _zMPRCalcSegDist( p0, p2, &w2 ) ) < dist ){
    dist = d;
    if( dir ) zVec3DCopy( &w2, dir );
  }
  if( ( d = _zMPRCalcSegDist( p1, p2, &w2 ) ) < dist ){
    dist = d;
    if( dir ) zVec3DCopy( &w2, dir );
  }
  return dist;
}

/* calculate penetration depth of colliding objects based on MPR algorithm. */
static bool _zMPRDepth(zMPRSimplex* portal, zVec3DData *data1, zVec3DData *data2, double *depth, zVec3D *pos, zVec3D *dir)
{
  zVec3D d;
  zMPRSlot s;
  int i, iter = 0;

  ZM_ITER_INIT( iter );
  for( i=0; i<iter; i++ ){
    /* compute portal direction and obtain next support point */
    _zMPRPortalDir( portal, &d );
    _zMPRSupportMap( portal, &s, data1, data2, &d );
    /* reached tolerance -> find penetration info */
    if( _zMPRPortalIsReached( portal, &s, &d ) ){
      if( depth && dir ){
        *depth = sqrt( _zMPRCalcDepth( &portal->slot[1].v, &portal->slot[2].v, &portal->slot[3].v, dir ) );
        zVec3DNormalizeNCDRC( dir );
      }
      if( pos ) _zMPRDepthPair( portal, pos );
      return true;
    }
    _zMPRExpandPortal( portal, &s );
  }
  ZM_ITER_WARN( iter );
  return false;
}

/* Minkowski Portal Refinement algorithm. */
bool zMPR(zVec3DData *data1, zVec3DData *data2)
{
  zMPRSimplex portal;

  switch( _zMPRFindPortal( &portal, data1, data2 ) ){
  case ZEO_MPR_PORTAL_OUTSIDE:   return false;
  case ZEO_MPR_PORTAL_TO_REFINE: return _zMPRRefinePortal( &portal, data1, data2 );
  default: ;
  }
  return true;
}

/* Minkowski Portal Refinement algorithm with penetration depth */
bool zMPRDepth(zVec3DData *data1, zVec3DData *data2, double *depth, zVec3D *pos, zVec3D *dir)
{
  zMPRSimplex portal;

  /* Phase 1: find portal */
  switch( _zMPRFindPortal( &portal, data1, data2 ) ){
  case ZEO_MPR_PORTAL_AT_POINT: /* contact at a point. */
    *depth = 0;
    _zVec3DZero( dir );
    zVec3DMid( &portal.slot[1].v1, &portal.slot[1].v2, pos );
    break;
  case ZEO_MPR_PORTAL_ON_SEG: /* contact on a segment */
    *depth = zVec3DNormalizeNCDRC( zVec3DCopy( &portal.slot[1].v, dir ) );
    zVec3DMid( &portal.slot[1].v1, &portal.slot[1].v2, pos );
    break;
  case ZEO_MPR_PORTAL_ON_PLANE: /* flat Minkowski difference */
    *depth = 0;
    _zVec3DZero( dir );
    _zMPRFlatPos( &portal, pos );
    break;
  case ZEO_MPR_PORTAL_TO_REFINE: /* Phase 2: refine portal */
    if( _zMPRRefinePortal( &portal, data1, data2 ) ){
      /* compute penetration depth */
      return _zMPRDepth( &portal, data1, data2, depth, pos, dir );
    }
  default: /* no collision */
    return false;
  }
  return true;
}

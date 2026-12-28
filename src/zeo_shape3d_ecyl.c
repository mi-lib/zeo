/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_shape3d_ecyl - 3D shapes: elliptic cylinder.
 */

#include <zeo/zeo_shape3d.h>

/* create a 3D elliptic cylinder. */
zECyl3D *zECyl3DCreate(zECyl3D *cyl, const zVec3D *center1, const zVec3D *center2, double radius1, double radius2, const zVec3D *ref, int div)
{
  zECyl3DSetCenter( cyl, 0, center1 );
  zECyl3DSetCenter( cyl, 1, center2 );
  zECyl3DSetRadius( cyl, 0, radius1 );
  zECyl3DSetRadius( cyl, 1, radius2 );
  if( !zECyl3DDefAxis( cyl, ref ) ) return NULL;
  zECyl3DSetDiv( cyl, div == 0 ? ZEO_SHAPE_DEFAULT_DIV : div );
  return cyl;
}

/* initialize a 3D elliptic cylinder. */
zECyl3D *zECyl3DInit(zECyl3D *cyl)
{
  zVec3DZero( zECyl3DCenter(cyl,0) );
  zVec3DZero( zECyl3DCenter(cyl,1) );
  zECyl3DSetRadius( cyl, 0, 0 );
  zECyl3DSetRadius( cyl, 1, 0 );
  zVec3DZero( zECyl3DRadVec(cyl,0) );
  zVec3DZero( zECyl3DRadVec(cyl,1) );
  zECyl3DSetDiv( cyl, ZEO_SHAPE_DEFAULT_DIV );
  return cyl;
}

/* allocate memory for a 3D elliptic cylinder. */
ZDEF_ALLOC_FUNCTION( zECyl3D )

/* copy a 3D elliptic cylinder to another. */
zECyl3D *zECyl3DCopy(const zECyl3D *src, zECyl3D *dest)
{
  zVec3DCopy( zECyl3DCenter(src,0), zECyl3DCenter(dest,0) );
  zVec3DCopy( zECyl3DCenter(src,1), zECyl3DCenter(dest,1) );
  zECyl3DSetRadius( dest, 0, zECyl3DRadius(src,0) );
  zECyl3DSetRadius( dest, 1, zECyl3DRadius(src,1) );
  zVec3DCopy( zECyl3DRadVec(src,0), zECyl3DRadVec(dest,0) );
  zVec3DCopy( zECyl3DRadVec(src,1), zECyl3DRadVec(dest,1) );
  zECyl3DSetDiv( dest, zECyl3DDiv(src) );
  return dest;
}

/* mirror a 3D elliptic cylinder. */
zECyl3D *zECyl3DMirror(const zECyl3D *src, zECyl3D *dest, zAxis axis)
{
  zECyl3DCopy( src, dest );
  zECyl3DCenter(dest,0)->e[(int)axis] *= -1;
  zECyl3DCenter(dest,1)->e[(int)axis] *= -1;
  zECyl3DRadVec(dest,0)->e[(int)axis] *= -1;
  zECyl3DRadVec(dest,1)->e[(int)axis] *= -1;
  zVec3DRevDRC( zECyl3DRadVec(dest,1) );
  return dest;
}

/* define orthonormal axes of the bottom face of a 3D elliptic cylinder. */
bool zECyl3DDefAxis(zECyl3D *cyl, const zVec3D *ref)
{
  zVec3D axis, r;
  double l;

  zECyl3DAxis( cyl, &axis );
  if( zVec3DNormalizeDRC( &axis, 0 ) == 0 ){
    ZRUNERROR( ZEO_ERR_SHAPE_ZEROC );
    return false;
  }
  if( ref && ( l = zVec3DNorm( ref ) ) > zTOL ){
    /* the component of the reference vector orthogonal to the axis. Its norm is compared with that
     * of the reference vector, so that a reference vector nearly parallel to the axis is rejected
     * regardless of the magnitude. */
    _zVec3DCat( ref, -_zVec3DInnerProd( &axis, ref ), &axis, &r );
    if( zVec3DNormalize( &r, zTOL * l, zECyl3DRadVec(cyl,0) ) > 0 ){
      /* the outer product of the two orthogonal unit vectors is also a unit vector. */
      _zVec3DOuterProd( &axis, zECyl3DRadVec(cyl,0), zECyl3DRadVec(cyl,1) );
      return true;
    }
    ZRUNWARN( ZEO_WARN_SHAPE_ECYL_PARALLEL_REF );
  }
  /* automatically defined if the reference vector is not given, zero, or parallel to the axis. */
  zVec3DOrthonormal( &axis, zECyl3DRadVec(cyl,0) ); /* never fails for a unit vector */
  _zVec3DOuterProd( &axis, zECyl3DRadVec(cyl,0), zECyl3DRadVec(cyl,1) );
  return true;
}

/* transform coordinates of a 3D elliptic cylinder. */
zECyl3D *zECyl3DXform(const zECyl3D *src, const zFrame3D *frame, zECyl3D *dest)
{
  zXform3D( frame, zECyl3DCenter(src,0), zECyl3DCenter(dest,0) );
  zXform3D( frame, zECyl3DCenter(src,1), zECyl3DCenter(dest,1) );
  zECyl3DSetRadius( dest, 0, zECyl3DRadius(src,0) );
  zECyl3DSetRadius( dest, 1, zECyl3DRadius(src,1) );
  zMulMat3DVec3D( zFrame3DAtt(frame), zECyl3DRadVec(src,0), zECyl3DRadVec(dest,0) );
  zMulMat3DVec3D( zFrame3DAtt(frame), zECyl3DRadVec(src,1), zECyl3DRadVec(dest,1) );
  zECyl3DSetDiv( dest, zECyl3DDiv(src) );
  return dest;
}

/* inversely transform coordinates of a 3D elliptic cylinder. */
zECyl3D *zECyl3DXformInv(const zECyl3D *src, const zFrame3D *frame, zECyl3D *dest)
{
  zXform3DInv( frame, zECyl3DCenter(src,0), zECyl3DCenter(dest,0) );
  zXform3DInv( frame, zECyl3DCenter(src,1), zECyl3DCenter(dest,1) );
  zECyl3DSetRadius( dest, 0, zECyl3DRadius(src,0) );
  zECyl3DSetRadius( dest, 1, zECyl3DRadius(src,1) );
  zMulMat3DTVec3D( zFrame3DAtt(frame), zECyl3DRadVec(src,0), zECyl3DRadVec(dest,0) );
  zMulMat3DTVec3D( zFrame3DAtt(frame), zECyl3DRadVec(src,1), zECyl3DRadVec(dest,1) );
  zECyl3DSetDiv( dest, zECyl3DDiv(src) );
  return dest;
}

/* the closest point on the boundary of an axis-aligned ellipse and the inside check of it. */
ZEO_ELEM_ELLIPSXD_SIGNED_CLOSEST( 2 )
ZEO_ELEM_ELLIPSXD_IS_INSIDE( 2 )

/* coordinates of a point in the frame of an elliptic cylinder, where the axial one is measured from
 * the bottom. The unit axis vector is stored in axis. It returns the length of the axis. */
static double _zECyl3DLocalCoord(const zECyl3D *ecyl, const zVec3D *point, zVec3D *axis, zVec3D *vs)
{
  zVec3D v;
  double l;

  zVec3DSub( point, zECyl3DCenter(ecyl,0), &v );
  zECyl3DAxis( ecyl, axis );
  l = zVec3DNormalizeDRC( axis, 0 );
  zVec3DCatRatio( zECyl3DRadVec(ecyl,0), zECyl3DRadVec(ecyl,1), axis, &v, vs->e );
  return l;
}

/* the closest point to a 3D elliptic cylinder. If boundary is true, the closest point on the boundary is
 * found and the signed distance is returned also for an inside point. Otherwise, an inside point itself is
 * the closest point, for which the iterative computation is not necessary.
 * The signed distance is max(e1,e2) if both e1 and e2 are non-positive, and the norm of the positive
 * ones of them otherwise, where e1 is the signed distance from the ellipse of the section, and e2 is
 * the excess of the axial coordinate over the both ends.
 * If the point is inside of the ellipse, e1 is not larger than -rmin(1-sqrt(q)), where rmin is the minimum
 * radius and q is the value of the quadratic form of the ellipse. The closest point on the ellipse is
 * not necessary if this bound is not larger than e2. */
static double _zECyl3DClosest(const zECyl3D *cyl, const zVec3D *point, bool boundary, zVec3D *closestpoint)
{
  zVec3D axis, vs;
  zVec2D ce;
  double l, q, e1, e2, end;

  l = _zECyl3DLocalCoord( cyl, point, &axis, &vs );
  e2 = _zMax( -vs.c.z, vs.c.z - l );
  end = vs.c.z < 0.5 * l ? 0 : l;
  if( zSqr( zECyl3DRadius(cyl,0) ) == 0 || zSqr( zECyl3DRadius(cyl,1) ) == 0 )
    q = HUGE_VAL; /* flat without the inside */
  else
    q = zSqr( vs.c.x / zECyl3DRadius(cyl,0) ) + zSqr( vs.c.y / zECyl3DRadius(cyl,1) );
  if( !boundary && q <= 1 && e2 <= 0 ){
    zVec3DCopy( point, closestpoint );
    return 0;
  }
  e1 = _zMin( zECyl3DRadius(cyl,0), zECyl3DRadius(cyl,1) ) * ( sqrt( q ) - 1 );
  if( q >= 1 || e1 > e2 )
    e1 = _zEllips2DSignedClosest( cyl->radius, (zVec2D*)vs.e, &ce );
  if( e1 > 0 || e1 > e2 ){ /* on the side */
    vs.c.x = ce.c.x;
    vs.c.y = ce.c.y;
    if( e2 > 0 ){
      vs.c.z = end;
      e1 = sqrt( e1*e1 + e2*e2 );
    }
  } else{ /* on the end */
    vs.c.z = end;
    e1 = e2;
  }
  zVec3DCat( zECyl3DCenter(cyl,0), vs.c.z, &axis, closestpoint );
  zVec3DCatDRC( closestpoint, vs.c.x, zECyl3DRadVec(cyl,0) );
  zVec3DCatDRC( closestpoint, vs.c.y, zECyl3DRadVec(cyl,1) );
  return e1;
}

/* the closest point to a 3D elliptic cylinder. */
double zECyl3DClosest(const zECyl3D *cyl, const zVec3D *point, zVec3D *closestpoint)
{
  return _zECyl3DClosest( cyl, point, false, closestpoint );
}

/* the signed closest point to a 3D elliptic cylinder. */
double zECyl3DSignedClosest(const zECyl3D *cyl, const zVec3D *point, zVec3D *closestpoint)
{
  return _zECyl3DClosest( cyl, point, true, closestpoint );
}

/* distance from a point to a 3D elliptic cylinder. */
double zECyl3DDistFromPoint(const zECyl3D *cyl, const zVec3D *point)
{
  zVec3D cp;

  return zECyl3DClosest( cyl, point, &cp );
}

/* signed distance from a point to an elliptic cylinder. */
double zECyl3DSignedDistFromPoint(const zECyl3D *ecyl, const zVec3D *point)
{
  zVec3D cp;

  return zECyl3DSignedClosest( ecyl, point, &cp );
}

/* check if a point is inside of an elliptic cylinder.
 * The signed distance (see _zECyl3DClosest()) is less than the margin m if and only if
 * e2 < m and e1 < m for e2 <= 0, or e1 < sqrt(m^2-e2^2) for e2 > 0. */
bool zECyl3DPointIsInside(const zECyl3D *ecyl, const zVec3D *point, double margin)
{
  zVec3D axis, vs;
  double l, e2;

  l = _zECyl3DLocalCoord( ecyl, point, &axis, &vs );
  if( ( e2 = _zMax( -vs.c.z, vs.c.z - l ) ) >= margin ) return false;
  return _zEllips2DIsInside( ecyl->radius, (zVec2D*)vs.e, e2 <= 0 ? margin : sqrt( margin*margin - e2*e2 ) );
}

/* height of a 3D elliptic cylinder. */
double zECyl3DHeight(const zECyl3D *cyl)
{
  zVec3D axis;

  return zVec3DNorm( zECyl3DAxis( cyl, &axis ) );
}

/* volume of a 3D elliptic cylinder. */
double zECyl3DVolume(const zECyl3D *cyl)
{
  return zPI * zECyl3DRadius(cyl,0) * zECyl3DRadius(cyl,1) * zECyl3DHeight(cyl);
}

/* barycenter of a 3D elliptic cylinder. */
zVec3D *zECyl3DBarycenter(const zECyl3D *cyl, zVec3D *center)
{
  return zVec3DMid( zECyl3DCenter(cyl,0), zECyl3DCenter(cyl,1), center );
}

/* inertia tensor about barycenter of a 3D elliptic cylinder from mass. */
zMat3D *zECyl3DBaryInertiaMass(const zECyl3D *cyl, double mass, zMat3D *inertia)
{
  double aa, bb, hh;
  zMat3D i, att;

  /* aligned inertia tensor */
  aa = 0.25 * mass * zSqr( zECyl3DRadius(cyl,0) );
  bb = 0.25 * mass * zSqr( zECyl3DRadius(cyl,1) );
  zECyl3DAxis( cyl, &att.b.z );
  hh = zVec3DSqrNorm(&att.b.z) * mass / 12.0;
  zMat3DCreate( &i,
    bb+hh, 0, 0,
    0, aa+hh, 0,
    0, 0, aa+bb );
  /* rotate */
  zVec3DCopy( zECyl3DRadVec(cyl,0), &att.b.x );
  zVec3DCopy( zECyl3DRadVec(cyl,1), &att.b.y );
  zVec3DNormalizeDRC( &att.b.z, 0 );
  return zRotMat3D( &att, &i, inertia );
}

/* inertia tensor about barycenter of a 3D elliptic cylinder. */
zMat3D *zECyl3DBaryInertia(const zECyl3D *cyl, double density, zMat3D *inertia)
{
  return zECyl3DBaryInertiaMass( cyl, density * zECyl3DVolume( cyl ), inertia );
}

/* convert a cylinder to an instance of elliptic cylinder. */
zECyl3D *zCyl3DToECyl3D(const zCyl3D *cylinder, zECyl3D *ecyl)
{
  zVec3D axis, ax, ay;

  zCyl3DAxis( cylinder, &axis );
  zVec3DOrthonormalSpace( &axis, &ax, &ay );
  return zECyl3DCreate( ecyl, zCyl3DCenter(cylinder,0), zCyl3DCenter(cylinder,1), zCyl3DRadius(cylinder), zCyl3DRadius(cylinder), &ax, zCyl3DDiv(cylinder) );
}

/* convert an elliptic cylinder to a polyhedron. */
zPH3D *zECyl3DToPH(const zECyl3D *cyl, zPH3D *ph)
{
  zVec3D *vert, d, r;
  zTri3D *face;
  double s, c;
  int i, j, n;

  if( !zPH3DAlloc( ph, zECyl3DDiv(cyl)*2, (zECyl3DDiv(cyl)-1)*4 ) )
    return NULL;
  vert = zPH3DVertBuf(ph);
  face = zPH3DFaceBuf(ph);

  zECyl3DAxis( cyl, &d );
  if( zVec3DNormalizeDRC( &d, 0 ) == 0 ){
    ZRUNERROR( ZEO_ERR_SHAPE_ZEROC );
    return NULL;
  }
  /* create vertices */
  for( i=0; i<zECyl3DDiv(cyl); i++ ){
    zSinCos( zPIx2 * i / zECyl3DDiv(cyl), &s, &c );
    zVec3DMul( zECyl3DRadVec(cyl,0), zECyl3DRadius(cyl,0)*c, &r );
    zVec3DCatDRC( &r, zECyl3DRadius(cyl,1)*s, zECyl3DRadVec(cyl,1) );
    /* vertices on the top rim */
    zVec3DAdd( zECyl3DCenter(cyl,0), &r, &vert[i] );
    /* vertices on the bottom rim */
    zVec3DAdd( zECyl3DCenter(cyl,1), &r, &vert[i+zECyl3DDiv(cyl)] );
  }
  /* -- faces -- */
  /* base 1 */
  for( n=0, i=2; i<zECyl3DDiv(cyl); i++ )
    zTri3DCreate( &face[n++], &vert[0], &vert[i], &vert[i-1] );
  /* side faces */
  for( i=0, j=zECyl3DDiv(cyl)-1; i<zECyl3DDiv(cyl); j=i++ ){
    zTri3DCreate( &face[n++], &vert[j], &vert[i], &vert[i+zECyl3DDiv(cyl)] );
    zTri3DCreate( &face[n++], &vert[j], &vert[i+zECyl3DDiv(cyl)], &vert[j+zECyl3DDiv(cyl)] );
  }
  /* base 2 */
  for( i=zPH3DVertNum(ph)-zECyl3DDiv(cyl); i<zPH3DVertNum(ph)-2; i++ )
    zTri3DCreate( &face[n++],
      &vert[zPH3DVertNum(ph)-1], &vert[i], &vert[i+1] );

  return ph;
}

/* convert an elliptic cylinder to a NURBS surface. */
zNURBS3D *zECyl3DToNURBS(const zECyl3D *cyl, zNURBS3D *nurbs)
{
  const double r[] = { 0, 1, 1, 0 };
  const double z[] = { 0, 0, 1, 1 };
  const double knot[] = { 0, 0, 1, 2, 3, 3 };
  zVec3D ax, ay, az;

  zVec3DMul( zECyl3DRadVec(cyl,0), zECyl3DRadius(cyl,0), &ax );
  zVec3DMul( zECyl3DRadVec(cyl,1), zECyl3DRadius(cyl,1), &ay );
  zECyl3DAxis( cyl, &az );
  return zNURBS3DCreateRevolution( nurbs, zECyl3DCenter(cyl,0), &ax, &ay, &az, r, z, NULL, 4, 1, knot );
}

/* parse ZTK format */

static void *_zECyl3DCenterFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  zVec3DFromZTK( zECyl3DCenter((zECyl3D*)obj,i), ztk );
  return obj; }
static void *_zECyl3DRadiusFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  zECyl3DRadius((zECyl3D*)obj,i) = ZTKDouble(ztk);
  return obj; }
static void *_zECyl3DRefFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  zVec3D ref;
  zVec3DFromZTK( &ref, ztk );
  zECyl3DDefAxis( (zECyl3D*)obj, &ref );
  return obj;
}
static void *_zECyl3DDivFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  zECyl3DDiv((zECyl3D*)obj) = zShape3DDivFromZTK(ztk);
  return obj; }

static bool _zECyl3DCenterFPrintZTK(FILE *fp, int i, const void *obj){
  zVec3DFPrint( fp, zECyl3DCenter((zECyl3D*)obj,i) );
  return true; }
static bool _zECyl3DRadiusFPrintZTK(FILE *fp, int i, const void *obj){
  fprintf( fp, "%.10g\n", zECyl3DRadius((zECyl3D*)obj,i) );
  return true; }
static bool _zECyl3DRefFPrintZTK(FILE *fp, int i, const void *obj){
  zVec3DFPrint( fp, zECyl3DRadVec((zECyl3D*)obj,0) );
  return true; }
static bool _zECyl3DDivFPrintZTK(FILE *fp, int i, const void *obj){
  fprintf( fp, "%d\n", zECyl3DDiv((zECyl3D*)obj) );
  return true; }

static const ZTKPrp __ztk_prp_shape_ecyl[] = {
  { ZTK_KEY_ZEO_SHAPE3D_CENTER, 2, _zECyl3DCenterFromZTK, _zECyl3DCenterFPrintZTK },
  { ZTK_KEY_ZEO_SHAPE3D_RADIUS, 2, _zECyl3DRadiusFromZTK, _zECyl3DRadiusFPrintZTK },
  { ZTK_KEY_ZEO_SHAPE3D_REF,    1, _zECyl3DRefFromZTK, _zECyl3DRefFPrintZTK },
  { ZTK_KEY_ZEO_SHAPE3D_DIV,    1, _zECyl3DDivFromZTK, _zECyl3DDivFPrintZTK },
};

/* print a 3D elliptic cylinder out to a file in a ZTK format. */
void zECyl3DFPrintZTK(FILE *fp, const zECyl3D *ecyl)
{
  _ZTKPrpKeyFPrint( fp, (void*)ecyl, __ztk_prp_shape_ecyl );
}

/* methods for abstraction */

static void *_zShape3DECylInit(void *body){
  return zECyl3DInit( (zECyl3D*)body ); }
static void *_zShape3DECylAlloc(void){
  return zECyl3DAlloc(); }
static void *_zShape3DECylClone(const void *src){
  zECyl3D *cln;
  return ( cln = zECyl3DAlloc() ) ? zECyl3DCopy( (const zECyl3D*)src, cln ) : NULL; }
static void *_zShape3DECylMirror(const void *src, zAxis axis){
  zECyl3D *mrr;
  return ( mrr = zECyl3DAlloc() ) ? zECyl3DMirror( (const zECyl3D*)src, mrr, axis ) : NULL; }
static void _zShape3DECylDestroy(void *body){}
static void *_zShape3DECylXform(const void *src, const zFrame3D *f, void *dest){
  return zECyl3DXform( (const zECyl3D*)src, f, (zECyl3D*)dest ); }
static void *_zShape3DECylXformInv(const void *src, const zFrame3D *f, void *dest){
  return zECyl3DXformInv( (const zECyl3D*)src, f, (zECyl3D*)dest ); }
static double _zShape3DECylClosest(const void *body, const zVec3D *p, zVec3D *cp){
  return zECyl3DClosest( (const zECyl3D*)body, p, cp ); }
static double _zShape3DECylSignedClosest(const void *body, const zVec3D *p, zVec3D *cp){
  return zECyl3DSignedClosest( (const zECyl3D*)body, p, cp ); }
static double _zShape3DECylDistFromPoint(const void *body, const zVec3D *p){
  return zECyl3DDistFromPoint( (const zECyl3D*)body, p ); }
static double _zShape3DECylSignedDistFromPoint(const void *body, const zVec3D *p){
  return zECyl3DSignedDistFromPoint( (const zECyl3D*)body, p ); }
static bool _zShape3DECylPointIsInside(const void *body, const zVec3D *p, double margin){
  return zECyl3DPointIsInside( (const zECyl3D*)body, p, margin ); }
static double _zShape3DECylVolume(const void *body){
  return zECyl3DVolume( (const zECyl3D*)body ); }
static zVec3D *_zShape3DECylBarycenter(const void *body, zVec3D *c){
  return zECyl3DBarycenter( (const zECyl3D*)body, c ); }
static zMat3D *_zShape3DECylBaryInertiaMass(const void *body, double mass, zMat3D *i){
  return zECyl3DBaryInertiaMass( (const zECyl3D*)body, mass, i ); }
static zMat3D *_zShape3DECylBaryInertia(const void *body, double density, zMat3D *i){
  return zECyl3DBaryInertia( (const zECyl3D*)body, density, i ); }
static zPH3D *_zShape3DECylToPH(const void *body, zPH3D *ph){
  return zECyl3DToPH( (const zECyl3D*)body, ph ); }
static zNURBS3D *_zShape3DECylToNURBS(const void *body, zNURBS3D *nurbs){
  return zECyl3DToNURBS( (const zECyl3D*)body, nurbs ); }
static void *_zShape3DECylFromZTK(void *body, ZTK *ztk){
  zECyl3DInit( (zECyl3D*)body );
  return _ZTKEvalKey( body, NULL, ztk, __ztk_prp_shape_ecyl ); }
static void _zShape3DECylFPrintZTK(FILE *fp, const void *body){
  zECyl3DFPrintZTK( fp, (const zECyl3D*)body ); }

zShape3DCom zeo_shape3d_ecyl_com = {
  "ellipticcylinder",
  _zShape3DECylInit,
  _zShape3DECylAlloc,
  _zShape3DECylClone,
  _zShape3DECylMirror,
  _zShape3DECylDestroy,
  _zShape3DECylXform,
  _zShape3DECylXformInv,
  _zShape3DECylClosest,
  _zShape3DECylSignedClosest,
  _zShape3DECylDistFromPoint,
  _zShape3DECylSignedDistFromPoint,
  _zShape3DECylPointIsInside,
  _zShape3DECylVolume,
  _zShape3DECylBarycenter,
  _zShape3DECylBaryInertiaMass,
  _zShape3DECylBaryInertia,
  _zShape3DECylToPH,
  _zShape3DECylToNURBS,
  _zShape3DECylFromZTK,
  _zShape3DECylFPrintZTK,
};

/* create a 3D shape as an elliptic cylinder. */
zShape3D *zShape3DECylCreate(zShape3D *shape, const zVec3D *center1, const zVec3D *center2, double radius1, double radius2, const zVec3D *ref, int div)
{
  zShape3DInit( shape );
  if( !( shape->body = zECyl3DAlloc() ) ) return NULL;
  if( !zECyl3DCreate( zShape3DECyl(shape), center1, center2, radius1, radius2, ref, div ) ){
    zFree( shape->body );
    return NULL;
  }
  shape->com = &zeo_shape3d_ecyl_com;
  return shape;
}

/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_shape3d_cone - 3D shapes: cone.
 */

#include <zeo/zeo_shape3d.h>

/* create a 3D cone. */
zCone3D *zCone3DCreate(zCone3D *cone, const zVec3D *center, const zVec3D *vert, double radius, int div)
{
  zCone3DSetCenter( cone, center );
  zCone3DSetVert( cone, vert );
  zCone3DSetRadius( cone, radius );
  zCone3DSetDiv( cone, div == 0 ? ZEO_SHAPE_DEFAULT_DIV : div );
  return cone;
}

/* initialize a 3D cone. */
zCone3D *zCone3DInit(zCone3D *cone)
{
  return zCone3DCreate( cone, ZVEC3DZERO, ZVEC3DZERO, 0, 0 );
}

/* allocate memory for a 3D cone. */
ZDEF_ALLOC_FUNCTION( zCone3D )

/* copy a 3D cone to another. */
zCone3D *zCone3DCopy(const zCone3D *src, zCone3D *dest)
{
  return zCone3DCreate( dest,
    zCone3DCenter(src), zCone3DVert(src), zCone3DRadius(src), zCone3DDiv(src) );
}

/* mirror a 3D cone. */
zCone3D *zCone3DMirror(const zCone3D *src, zCone3D *dest, zAxis axis)
{
  zCone3DCopy( src, dest );
  zCone3DCenter(dest)->e[(int)axis] *= -1;
  zCone3DVert(dest)->e[(int)axis] *= -1;
  return dest;
}

/* transform coordinates of a 3D cone. */
zCone3D *zCone3DXform(const zCone3D *src, const zFrame3D *frame, zCone3D *dest)
{
  zXform3D( frame, zCone3DCenter(src), zCone3DCenter(dest) );
  zXform3D( frame, zCone3DVert(src), zCone3DVert(dest) );
  zCone3DSetRadius( dest, zCone3DRadius(src) );
  zCone3DSetDiv( dest, zCone3DDiv(src) );
  return dest;
}

/* inversely transform coordinates of a 3D cone. */
zCone3D *zCone3DXformInv(const zCone3D *src, const zFrame3D *frame, zCone3D *dest)
{
  zXform3DInv( frame, zCone3DCenter(src), zCone3DCenter(dest) );
  zXform3DInv( frame, zCone3DVert(src), zCone3DVert(dest) );
  zCone3DSetRadius( dest, zCone3DRadius(src) );
  zCone3DSetDiv( dest, zCone3DDiv(src) );
  return dest;
}

/* the closest point to a 3D cone. */
double zCone3DClosest(const zCone3D *cone, const zVec3D *point, zVec3D *closestpoint)
{
  zVec3D axis, v, s, g;
  double l, r, d;

  zCone3DAxis( cone, &axis );
  l = zVec3DNormalizeDRC( &axis, 0 );
  zVec3DSub( point, zCone3DCenter(cone), &v );
  d = zVec3DInnerProd( &axis, &v );
  zVec3DCat( &v, -d, &axis, &s );
  r = zVec3DNormalizeDRC( &s, 0 );
  if( d < 0 ){
    if( r < zCone3DRadius(cone) ){
      zVec3DCat( point, -d, &axis, closestpoint );
      return -d;
    }
  } else{
    if( r < l*(d-l)/zCone3DRadius(cone) ){
      zVec3DCopy( zCone3DVert(cone), closestpoint );
      return sqrt( zSqr(d-l) + r*r );
    }
    if( d/l + r/zCone3DRadius(cone) <= 1 ){
      zVec3DCopy( point, closestpoint );
      return 0;
    }
    if( r <= l*d/zCone3DRadius(cone) + zCone3DRadius(cone) ){
      zVec3DMul( &s, zCone3DRadius(cone), &g );
      zVec3DCatDRC( &g, -l, &axis );
      zVec3DNormalizeDRC( &g, 0 );
      zVec3DSub( point, zCone3DVert(cone), &v );
      zVec3DCat( zCone3DVert(cone), zVec3DInnerProd(&v,&g), &g, closestpoint );
      return zVec3DDist( point, closestpoint );
    }
  }
  zVec3DCat( zCone3DCenter(cone), zCone3DRadius(cone), &s, closestpoint );
  return sqrt( d*d + zSqr(r-zCone3DRadius(cone)) );
}

/* distance from a point to a 3D cone. */
double zCone3DDistFromPoint(const zCone3D *cone, const zVec3D *point)
{
  zVec3D axis, v, s, g;
  double l, r, d;

  zCone3DAxis( cone, &axis );
  l = zVec3DNormalizeDRC( &axis, 0 );
  zVec3DSub( point, zCone3DCenter(cone), &v );
  d = zVec3DInnerProd( &axis, &v );
  zVec3DCat( &v, -d, &axis, &s );
  r = zVec3DNormalizeDRC( &s, 0 );
  if( d < 0 ){
    if( r < zCone3DRadius(cone) ) return -d;
  } else{
    if( r < l*(d-l)/zCone3DRadius(cone) )
      return sqrt( zSqr(d-l) + r*r );
    if( d/l + r/zCone3DRadius(cone) <= 1 )
      return 0;
    if( r <= l*d/zCone3DRadius(cone) + zCone3DRadius(cone) ){
      zVec3DMul( &s, zCone3DRadius(cone), &g );
      zVec3DCatDRC( &g, -l, &axis );
      zVec3DNormalizeDRC( &g, 0 );
      zVec3DSub( point, zCone3DVert(cone), &v );
      return zVec3DOuterProdNorm( &v, &g );
    }
  }
  return sqrt( d*d + zSqr(r-zCone3DRadius(cone)) );
}

/* signed distance from a point to a cone.
 * It is computed on the half plane which contains the axis and the point, where the section of the
 * cone is a triangle and its boundary consists of the base and the slant edges. */
double zCone3DSignedDistFromPoint(const zCone3D *cone, const zVec3D *point)
{
  zVec3D axis, v;
  double l, r, d, rr, l2, t, db, ds;

  zCone3DAxis( cone, &axis );
  l = zVec3DNormalizeDRC( &axis, 0 );
  zVec3DSub( point, zCone3DCenter(cone), &v );
  d = zVec3DInnerProd( &axis, &v ); /* axial coordinate from the base */
  r = zVec3DOuterProdNorm( &axis, &v ); /* radial coordinate */
  rr = zCone3DRadius(cone);
  /* distance from the base edge */
  db = r <= rr ? fabs( d ) : sqrt( d*d + zSqr(r-rr) );
  /* distance from the slant edge from (0,rr) to (l,0) */
  t = ( l2 = l*l + rr*rr ) > 0 ? zLimit( ( d*l - (r-rr)*rr ) / l2, 0, 1 ) : 0;
  ds = sqrt( zSqr( d - t*l ) + zSqr( r - rr + t*rr ) );
  return d >= 0 && d*rr + r*l <= l*rr ? /* inside */
    -_zMin( db, ds ) : _zMin( db, ds );
}

/* check if a point is inside of a cone. */
bool zCone3DPointIsInside(const zCone3D *cone, const zVec3D *point, double margin)
{
  return zCone3DSignedDistFromPoint( cone, point ) < margin;
}

/* height of a 3D cone. */
double zCone3DHeight(const zCone3D *cone)
{
  zVec3D axis;

  return zVec3DNorm( zCone3DAxis( cone, &axis ) );
}

/* volume of a 3D cone. */
double zCone3DVolume(const zCone3D *cone)
{
  return zPI * zSqr(zCone3DRadius(cone)) * zCone3DHeight(cone) / 3;
}

/* barycenter of a 3D cone. */
zVec3D *zCone3DBarycenter(const zCone3D *cone, zVec3D *center)
{
  return zVec3DInterDiv( zCone3DCenter(cone), zCone3DVert(cone), 0.25, center );
}

/* inertia tensor about barycenter of a 3D cone from mass. */
zMat3D *zCone3DBaryInertiaMass(const zCone3D *cone, double mass, zMat3D *inertia)
{
  double rr, hh;
  zMat3D i, att;

  /* aligned inertia tensor */
  rr = 3 * mass * zSqr(zCone3DRadius(cone));
  zCone3DAxis( cone, &att.b.z );
  hh = 0.75 * mass * zVec3DSqrNorm(&att.b.z);
  zMat3DCreate( &i,
    0.05*(rr+hh), 0, 0,
    0, 0.05*(rr+hh), 0,
    0, 0, 0.1*rr );
  /* rotate */
  zVec3DOrthonormalSpace( &att.b.z, &att.b.x, &att.b.y );
  return zRotMat3D( &att, &i, inertia );
}

/* inertia tensor about barycenter of a 3D cone. */
zMat3D *zCone3DBaryInertia(const zCone3D *cone, double density, zMat3D *inertia)
{
  return zCone3DBaryInertiaMass( cone, density * zCone3DVolume( cone ), inertia );
}

/* convert a cone to a polyhedron. */
zPH3D *zCone3DToPH(const zCone3D *cone, zPH3D *ph)
{
  zVec3D *vert, d, s, r, aa;
  zTri3D *face;
  int i, j, n;

  if( !zPH3DAlloc( ph, zCone3DDiv(cone)+1, zCone3DDiv(cone)*2-2 ) )
    return NULL;
  vert = zPH3DVertBuf( ph );
  face = zPH3DFaceBuf( ph );

  zCone3DAxis( cone, &d );
  if( zVec3DIsTiny( &d ) ){
    ZRUNERROR( ZEO_ERR_SHAPE_ZEROC );
    return NULL;
  }
  zVec3DNormalizeDRC( &d, 0 );
  /* one radial vector */
  zVec3DOrthonormal( &d, &s );
  zVec3DMulDRC( &s, zCone3DRadius(cone) );
  /* create vertices */
  zVec3DCopy( zCone3DVert(cone), &vert[0] );
  for( i=0; i<zCone3DDiv(cone); ){
    zVec3DMul( &d, zPIx2 * i / zCone3DDiv(cone), &aa );
    zVec3DRot( &s, &aa, &r );
    /* vertices on the bottom rim */
    zVec3DAdd( zCone3DCenter(cone), &r, &vert[++i] );
  }
  /* -- faces -- */
  /* side faces */
  for( n=0, i=1, j=zCone3DDiv(cone); i<=zCone3DDiv(cone); j=i++ )
    zTri3DCreate( &face[n++], &vert[0], &vert[j], &vert[i] );
  /* base */
  for( i=3; i<=zCone3DDiv(cone); i++ )
    zTri3DCreate( &face[n++], &vert[1], &vert[i], &vert[i-1] );

  return ph;
}

/* convert a cone to a NURBS surface. */
zNURBS3D *zCone3DToNURBS(const zCone3D *cone, zNURBS3D *nurbs)
{
  const double z[] = { 0, 0, 1 };
  const double knot[] = { 0, 0, 1, 2, 2 };
  double r[] = { 0, 0, 0 };
  zVec3D ax, ay, az;

  r[1] = zCone3DRadius(cone);
  zCone3DAxis( cone, &az );
  zVec3DOrthoSpace( &az, &ax, &ay );
  return zNURBS3DCreateRevolution( nurbs, zCone3DCenter(cone), &ax, &ay, &az, r, z, NULL, 3, 1, knot );
}

/* parse ZTK format */

static void *_zCone3DCenterFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  zVec3DFromZTK( zCone3DCenter((zCone3D*)obj), ztk );
  return obj;
}
static void *_zCone3DVertFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  zVec3DFromZTK( zCone3DVert((zCone3D*)obj), ztk );
  return obj;
}
static void *_zCone3DRadiusFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  zCone3DRadius((zCone3D*)obj) = ZTKDouble(ztk);
  return obj;
}
static void *_zCone3DDivFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  zCone3DDiv((zCone3D*)obj) = zShape3DDivFromZTK(ztk);
  return obj; }

static bool _zCone3DCenterFPrintZTK(FILE *fp, int i, const void *obj){
  zVec3DFPrint( fp, zCone3DCenter((zCone3D*)obj) );
  return true; }
static bool _zCone3DVertFPrintZTK(FILE *fp, int i, const void *obj){
  zVec3DFPrint( fp, zCone3DVert((zCone3D*)obj) );
  return true; }
static bool _zCone3DRadiusFPrintZTK(FILE *fp, int i, const void *obj){
  fprintf( fp, "%.10g\n", zCone3DRadius((const zCone3D*)obj) );
  return true; }
static bool _zCone3DDivFPrintZTK(FILE *fp, int i, const void *obj){
  fprintf( fp, "%d\n", zCone3DDiv((const zCone3D*)obj) );
  return true; }

static const ZTKPrp __ztk_prp_shape_cone[] = {
  { ZTK_KEY_ZEO_SHAPE3D_CENTER, 1, _zCone3DCenterFromZTK, _zCone3DCenterFPrintZTK },
  { ZTK_KEY_ZEO_SHAPE3D_VERT,   1, _zCone3DVertFromZTK, _zCone3DVertFPrintZTK },
  { ZTK_KEY_ZEO_SHAPE3D_RADIUS, 1, _zCone3DRadiusFromZTK, _zCone3DRadiusFPrintZTK },
  { ZTK_KEY_ZEO_SHAPE3D_DIV,    1, _zCone3DDivFromZTK, _zCone3DDivFPrintZTK },
};

/* print a 3D cone out to a file in a ZTK format. */
void zCone3DFPrintZTK(FILE *fp, const zCone3D *cone)
{
  _ZTKPrpKeyFPrint( fp, (void*)cone, __ztk_prp_shape_cone );
}

/* methods for abstraction */

static void *_zShape3DConeInit(void *body){
  return zCone3DInit( (zCone3D*)body ); }
static void *_zShape3DConeAlloc(void){
  return zCone3DAlloc(); }
static void *_zShape3DConeClone(const void *src){
  zCone3D *cln;
  return ( cln = zCone3DAlloc() ) ? zCone3DCopy( (const zCone3D*)src, cln ) : NULL; }
static void *_zShape3DConeMirror(const void *src, zAxis axis){
  zCone3D *mrr;
  return ( mrr = zCone3DAlloc() ) ? zCone3DMirror( (const zCone3D*)src, mrr, axis ) : NULL; }
static void _zShape3DConeDestroy(void *body){}
static void *_zShape3DConeXform(const void *src, const zFrame3D *f, void *dest){
  return zCone3DXform( (const zCone3D*)src, f, (zCone3D*)dest ); }
static void *_zShape3DConeXformInv(const void *src, const zFrame3D *f, void *dest){
  return zCone3DXformInv( (const zCone3D*)src, f, (zCone3D*)dest ); }
static double _zShape3DConeClosest(const void *body, const zVec3D *p, zVec3D *cp){
  return zCone3DClosest( (const zCone3D*)body, p, cp ); }
static double _zShape3DConeDistFromPoint(const void *body, const zVec3D *p){
  return zCone3DDistFromPoint( (const zCone3D*)body, p ); }
static double _zShape3DConeSignedDistFromPoint(const void *body, const zVec3D *p){
  return zCone3DSignedDistFromPoint( (const zCone3D*)body, p ); }
static bool _zShape3DConePointIsInside(const void *body, const zVec3D *p, double margin){
  return zCone3DPointIsInside( (const zCone3D*)body, p, margin ); }
static double _zShape3DConeVolume(const void *body){
  return zCone3DVolume( (const zCone3D*)body ); }
static zVec3D *_zShape3DConeBarycenter(const void *body, zVec3D *c){
  return zCone3DBarycenter( (const zCone3D*)body, c ); }
static zMat3D *_zShape3DConeBaryInertiaMass(const void *body, double mass, zMat3D *i){
  return zCone3DBaryInertiaMass( (const zCone3D*)body, mass, i ); }
static zMat3D *_zShape3DConeBaryInertia(const void *body, double density, zMat3D *i){
  return zCone3DBaryInertia( (const zCone3D*)body, density, i ); }
static zPH3D *_zShape3DConeToPH(const void *body, zPH3D *ph){
  return zCone3DToPH( (const zCone3D*)body, ph ); }
static zNURBS3D *_zShape3DConeToNURBS(const void *body, zNURBS3D *nurbs){
  return zCone3DToNURBS( (const zCone3D*)body, nurbs ); }
static void *_zShape3DConeFromZTK(void *body, ZTK *ztk){
  zCone3DInit( (zCone3D*)body );
  return _ZTKEvalKey( body, NULL, ztk, __ztk_prp_shape_cone ); }
static void _zShape3DConeFPrintZTK(FILE *fp, const void *body){
  zCone3DFPrintZTK( fp, (const zCone3D*)body ); }

zShape3DCom zeo_shape3d_cone_com = {
  "cone",
  _zShape3DConeInit,
  _zShape3DConeAlloc,
  _zShape3DConeClone,
  _zShape3DConeMirror,
  _zShape3DConeDestroy,
  _zShape3DConeXform,
  _zShape3DConeXformInv,
  _zShape3DConeClosest,
  _zShape3DConeDistFromPoint,
  _zShape3DConeSignedDistFromPoint,
  _zShape3DConePointIsInside,
  _zShape3DConeVolume,
  _zShape3DConeBarycenter,
  _zShape3DConeBaryInertiaMass,
  _zShape3DConeBaryInertia,
  _zShape3DConeToPH,
  _zShape3DConeToNURBS,
  _zShape3DConeFromZTK,
  _zShape3DConeFPrintZTK,
};

/* create a 3D shape as a cone. */
zShape3D *zShape3DConeCreate(zShape3D *shape, const zVec3D *center, const zVec3D *vert, double radius, int div)
{
  zShape3DInit( shape );
  if( !( shape->body = zCone3DAlloc() ) ) return NULL;
  zCone3DCreate( zShape3DCone(shape), center, vert, radius, div );
  shape->com = &zeo_shape3d_cone_com;
  return shape;
}

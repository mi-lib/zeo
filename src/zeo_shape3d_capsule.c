/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_shape3d_capsule - 3D shapes: capsule.
 */

#include <zeo/zeo_shape3d.h>

/* check if the centers of the both ends of a 3D capsule coincide, namely, if it is a sphere. */
static bool _zCapsule3DIsSphere(const zCapsule3D *capsule)
{
  return zVec3DDist( zCapsule3DCenter(capsule,0), zCapsule3DCenter(capsule,1) ) <= zTOL;
}

/* convert a 3D capsule to a sphere. */
static zSphere3D *_zCapsule3DToSphere3D(const zCapsule3D *capsule, zSphere3D *sphere)
{
  return zSphere3DCreate( sphere, zCapsule3DCenter(capsule,0), zCapsule3DRadius(capsule), zCapsule3DDiv(capsule) );
}

static void _zCapsule3DClosestPrep(const zCapsule3D *capsule, const zVec3D *point, zVec3D *axis, zVec3D *v, double *l, double *r, double *d)
{
  zCapsule3DAxis( capsule, axis );
  _zVec3DSub( point, zCapsule3DCenter(capsule,0), v );
  if( _zCapsule3DIsSphere( capsule ) ){
    *l = *r = 0;
    *d = -1; /* the closest point on the axis is regarded as the center of the bottom */
    return;
  }
  *l = zVec3DNormalizeDRC( axis, 0 );
  *r = zVec3DOuterProdNorm( v, axis );
  *d = zVec3DInnerProd( axis, v ) ;
}

/* the closest point to a 3D capsule. */
double zCapsule3DClosest(const zCapsule3D *capsule, const zVec3D *point, zVec3D *closestpoint)
{
  zVec3D axis, v, cr;
  const zVec3D *c;
  double l, r, d;

  _zCapsule3DClosestPrep( capsule, point, &axis, &v, &l, &r, &d );
  if( d >= 0 && d <= l ){
    if( r <= zCapsule3DRadius(capsule) ){
      zVec3DCopy( point, closestpoint );
      return 0;
    }
    zVec3DMul( &axis, d, &cr );
    zVec3DSubDRC( &v, &cr );
    zVec3DCat( point, -(r-zCapsule3DRadius(capsule))/zVec3DNorm(&v), &v, closestpoint );
    return r - zCapsule3DRadius(capsule);
  }
  if( d > l ){
    c = zCapsule3DCenter(capsule,1);
  } else
    c = zCapsule3DCenter(capsule,0);
  zVec3DSub( point, c, &cr );
  if( ( r = zVec3DNorm( &cr ) ) <= zCapsule3DRadius(capsule) ){
    zVec3DCopy( point, closestpoint );
    return 0;
  }
  zVec3DCat( c, zCapsule3DRadius(capsule)/r, &cr, closestpoint );
  return r - zCapsule3DRadius(capsule);
}

/* distance from a point to a 3D capsule. */
double zCapsule3DDistFromPoint(const zCapsule3D *capsule, const zVec3D *point)
{
  zVec3D axis, v;
  double l, r, d;

  _zCapsule3DClosestPrep( capsule, point, &axis, &v, &l, &r, &d );
  if( d >= 0 && d <= l )
    return r <= zCapsule3DRadius(capsule) ? 0 : r - zCapsule3DRadius(capsule);
  if( d > l )
    return ( r = zVec3DDist( point, zCapsule3DCenter(capsule,1) ) ) < zCapsule3DRadius(capsule) ? 0 : r - zCapsule3DRadius(capsule);
  return ( r = zVec3DDist( point, zCapsule3DCenter(capsule,0) ) ) < zCapsule3DRadius(capsule) ? 0 : r - zCapsule3DRadius(capsule);
}

/* signed distance from a point to a 3D capsule, which is the distance from the point to the axis
 * segment minus the radius. */
double zCapsule3DSignedDistFromPoint(const zCapsule3D *capsule, const zVec3D *point)
{
  zVec3D axis, v;
  double l, r, d;

  _zCapsule3DClosestPrep( capsule, point, &axis, &v, &l, &r, &d );
  if( d > l )
    r = zVec3DDist( point, zCapsule3DCenter(capsule,1) );
  else if( d < 0 )
    r = zVec3DDist( point, zCapsule3DCenter(capsule,0) );
  return r - zCapsule3DRadius(capsule);
}

/* check if a point is inside of a capsule. */
bool zCapsule3DPointIsInside(const zCapsule3D *capsule, const zVec3D *point, double margin)
{
  return zCapsule3DSignedDistFromPoint( capsule, point ) < margin;
}

/* height of a 3D capsule. */
double zCapsule3DHeight(const zCapsule3D *capsule)
{
  return zCyl3DHeight( capsule ) + zCapsule3DRadius( capsule ) * 2;
}

/* volume of a 3D capsule. */
double zCapsule3DVolume(const zCapsule3D *capsule)
{
  return zCyl3DVolume( capsule ) + 4 * zPI * zCube( zCapsule3DRadius(capsule) ) / 3.0;
}

/* inertia tensor about barycenter of a 3D capsule from mass. */
zMat3D *zCapsule3DBaryInertiaMass(const zCapsule3D *capsule, double mass, zMat3D *inertia)
{
  return zCapsule3DBaryInertia( capsule, mass / zCapsule3DVolume( capsule ), inertia );
}

/* inertia tensor about barycenter of a 3D capsule. */
zMat3D *zCapsule3DBaryInertia(const zCapsule3D *capsule, double density, zMat3D *inertia)
{
  double r, r2, h, m, izz, ixx;
  zMat3D i, att;

  /* aligned inertia tensor */
  r2 = zSqr( ( r = zCapsule3DRadius(capsule) ) );
  zCapsule3DAxis( capsule, &att.b.z );
  h = zVec3DNorm(&att.b.z);
  m = density * zPI;
  izz = m * r2 * r2 * ( 8.0 * r / 15 + 0.5 * h );
  ixx = m * r2 * ( r2 * ( 8.0 * r / 15 + 0.75 * h ) + ( r + 0.25 * h ) * h * h / 3.0 );
  zMat3DCreate( &i,
    ixx, 0, 0,
    0, ixx, 0,
    0, 0, izz );
  if( _zCapsule3DIsSphere( capsule ) ) return zMat3DCopy( &i, inertia );
  /* rotate */
  zVec3DOrthonormalSpace( &att.b.z, &att.b.x, &att.b.y );
  return zRotMat3D( &att, &i, inertia );
}

/* convert a capsule to a polyhedron. */
zPH3D *zCapsule3DToPH(const zCapsule3D *capsule, zPH3D *ph)
{
  zVec3D *vert, d, dr, s, r, aa;
  zTri3D *face;
  int i, j, j2, n, nh, n1, n2, n3, n4;
  double lat;
  zSphere3D sphere;

  if( _zCapsule3DIsSphere( capsule ) )
    return zSphere3DToPH( _zCapsule3DToSphere3D( capsule, &sphere ), ph );
  zCapsule3DAxis( capsule, &d );
  /* number of latitudinal divisions of each hemisphere, which is a quarter of the longitudinal
   * divisions rounded up */
  if( ( nh = ( zCapsule3DDiv(capsule) + 3 ) / 4 ) < 1 ) nh = 1;
  if( !zPH3DAlloc( ph, 2*nh*zCapsule3DDiv(capsule) + 2, 4*nh*zCapsule3DDiv(capsule) ) )
    return NULL;
  vert = zPH3DVertBuf( ph );
  face = zPH3DFaceBuf( ph );

  zVec3DNormalizeDRC( &d, 0 );
  /* one radial vector */
  zVec3DOrthonormal( &d, &s );
  zVec3DMulDRC( &s, zCapsule3DRadius(capsule) );
  zVec3DMul( &d, zCapsule3DRadius(capsule), &dr );
  /* -- vertices -- */
  /* north pole vertex */
  zVec3DAdd( zCapsule3DCenter(capsule,1), &dr, &vert[0] );
  /* north hemisphere vertices */
  for( n=0, i=1; i<=nh; i++ ){
    lat = zPI_2 * i / nh;
    zVec3DMul( &dr, cos(lat), &r );
    zVec3DCatDRC( &r, sin(lat), &s );
    for( j=0; j<zCapsule3DDiv(capsule); j++ ){
      zVec3DMul( &d, zPIx2 * j / zCapsule3DDiv(capsule), &aa );
      zVec3DRot( &r, &aa, &vert[++n] );
      zVec3DAddDRC( &vert[n], zCapsule3DCenter(capsule,1) );
    }
  }
  /* south hemisphere vertices */
  zVec3DRevDRC( &dr );
  for( i=nh; i>=1; i-- ){
    lat = zPI_2 * i / nh;
    zVec3DMul( &dr, cos(lat), &r );
    zVec3DCatDRC( &r, sin(lat), &s );
    for( j=0; j<zCapsule3DDiv(capsule); j++ ){
      zVec3DMul( &d, zPIx2 * j / zCapsule3DDiv(capsule), &aa );
      zVec3DRot( &r, &aa, &vert[++n] );
      zVec3DAddDRC( &vert[n], zCapsule3DCenter(capsule,0) );
    }
  }
  /* south pole vertex */
  zVec3DAdd( zCapsule3DCenter(capsule,0), &dr, &vert[++n] );
  /* -- faces -- */
  /* arctic faces */
  for( n=0, j=1, j2=zCapsule3DDiv(capsule); j<=zCapsule3DDiv(capsule); j++, j2=j-1 )
    zTri3DCreate( &face[n++], &vert[0], &vert[j2], &vert[j] );
  /* general faces */
  nh *= 2;
  for( i=1; i<nh; i++ ){
    for( j=1, j2=zCapsule3DDiv(capsule); j<=zCapsule3DDiv(capsule); j++, j2=j-1 ){
      n4 = ( n1 = zCapsule3DDiv(capsule)*i+j2 ) - zCapsule3DDiv(capsule);
      n3 = ( n2 = zCapsule3DDiv(capsule)*i+j  ) - zCapsule3DDiv(capsule);
      zTri3DCreate( &face[n++], &vert[n1], &vert[n3], &vert[n4] );
      zTri3DCreate( &face[n++], &vert[n1], &vert[n2], &vert[n3] );
    }
  }
  /* antarctic faces */
  for( j=zCapsule3DDiv(capsule)+1, j2=2; j>1; j--, j2=j+1 )
    zTri3DCreate( &face[n++], &vert[zPH3DVertNum(ph)-1], &vert[zPH3DVertNum(ph)-j], &vert[zPH3DVertNum(ph)-j2] );
  return ph;
}

/* convert a capsule to a NURBS surface. */
zNURBS3D *zCapsule3DToNURBS(const zCapsule3D *capsule, zNURBS3D *nurbs)
{
  const double knot[] = { 0, 0, 0, 1, 1, 2, 2, 3, 3, 3 };
  double r[7], z[7], w[7], radius, h;
  zSphere3D sphere;
  zVec3D ax, ay, az;
  int i;

  radius = zCapsule3DRadius(capsule);
  if( _zCapsule3DIsSphere( capsule ) )
    return zSphere3DToNURBS( _zCapsule3DToSphere3D( capsule, &sphere ), nurbs );
  zCapsule3DAxis( capsule, &az );
  h = zVec3DNormalizeDRC( &az, 0 );
  zVec3DOrthoSpace( &az, &ax, &ay );
  /* a quarter arc, a line segment and a quarter arc */
  for( i=0; i<7; i++ ){
    r[i] = i == 0 || i == 6 ? 0 : radius;
    w[i] = i == 1 || i == 5 ? 1.0/sqrt(2) : 1.0;
  }
  z[0] = z[1] = -radius;
  z[2] = 0;
  z[3] = 0.5 * h;
  z[4] = h;
  z[5] = z[6] = h + radius;
  return zNURBS3DCreateRevolution( nurbs, zCapsule3DCenter(capsule,0), &ax, &ay, &az, r, z, w, 7, 2, knot );
}

/* parse ZTK format */

static void *_zCapsule3DCenterFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  zVec3DFromZTK( zCapsule3DCenter((zCapsule3D*)obj,i), ztk );
  return obj;
}
static void *_zCapsule3DRadiusFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  zCapsule3DRadius((zCapsule3D*)obj) = ZTKDouble(ztk);
  return obj;
}
static void *_zCapsule3DDivFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  zCapsule3DDiv((zCapsule3D*)obj) = zShape3DDivFromZTK(ztk);
  return obj; }

static bool _zCapsule3DCenterFPrintZTK(FILE *fp, int i, const void *obj){
  zVec3DFPrint( fp, zCapsule3DCenter((zCapsule3D*)obj,i) );
  return true; }
static bool _zCapsule3DRadiusFPrintZTK(FILE *fp, int i, const void *obj){
  fprintf( fp, "%.10g\n", zCapsule3DRadius((zCapsule3D*)obj) );
  return true; }
static bool _zCapsule3DDivFPrintZTK(FILE *fp, int i, const void *obj){
  fprintf( fp, "%d\n", zCapsule3DDiv((zCapsule3D*)obj) );
  return true; }

static const ZTKPrp __ztk_prp_shape_capsule[] = {
  { ZTK_KEY_ZEO_SHAPE3D_CENTER, 2, _zCapsule3DCenterFromZTK, _zCapsule3DCenterFPrintZTK },
  { ZTK_KEY_ZEO_SHAPE3D_RADIUS, 1, _zCapsule3DRadiusFromZTK, _zCapsule3DRadiusFPrintZTK },
  { ZTK_KEY_ZEO_SHAPE3D_DIV,    1, _zCapsule3DDivFromZTK, _zCapsule3DDivFPrintZTK },
};

/* print a 3D capsule out to a file in a ZTK format. */
void zCapsule3DFPrintZTK(FILE *fp, const zCapsule3D *capsule)
{
  _ZTKPrpKeyFPrint( fp, (void *)capsule, __ztk_prp_shape_capsule );
}

/* methods for abstraction */

static void *_zShape3DCapsuleInit(void *body){
  return zCapsule3DInit( (zCapsule3D*)body ); }
static void *_zShape3DCapsuleAlloc(void){
  return zCapsule3DAlloc(); }
static void *_zShape3DCapsuleClone(const void *src){
  zCapsule3D *cln;
  return ( cln = zCapsule3DAlloc() ) ? zCapsule3DCopy( (const zCapsule3D*)src, cln ) : NULL; }
static void *_zShape3DCapsuleMirror(const void *src, zAxis axis){
  zCapsule3D *mrr;
  return ( mrr = zCapsule3DAlloc() ) ? zCapsule3DMirror( (const zCapsule3D*)src, mrr, axis ) : NULL; }
static void _zShape3DCapsuleDestroy(void *body){}
static void *_zShape3DCapsuleXform(const void *src, const zFrame3D *f, void *dest){
  return zCapsule3DXform( (const zCapsule3D*)src, f, (zCapsule3D*)dest ); }
static void *_zShape3DCapsuleXformInv(const void *src, const zFrame3D *f, void *dest){
  return zCapsule3DXformInv( (const zCapsule3D*)src, f, (zCapsule3D*)dest ); }
static double _zShape3DCapsuleClosest(const void *body, const zVec3D *p, zVec3D *cp){
  return zCapsule3DClosest( (const zCapsule3D*)body, p, cp ); }
static double _zShape3DCapsuleDistFromPoint(const void *body, const zVec3D *p){
  return zCapsule3DDistFromPoint( (const zCapsule3D*)body, p ); }
static double _zShape3DCapsuleSignedDistFromPoint(const void *body, const zVec3D *p){
  return zCapsule3DSignedDistFromPoint( (const zCapsule3D*)body, p ); }
static bool _zShape3DCapsulePointIsInside(const void *body, const zVec3D *p, double margin){
  return zCapsule3DPointIsInside( (const zCapsule3D*)body, p, margin ); }
static double _zShape3DCapsuleVolume(const void *body){
  return zCapsule3DVolume( (const zCapsule3D*)body ); }
static zVec3D *_zShape3DCapsuleBarycenter(const void *body, zVec3D *c){
  return zCapsule3DBarycenter( (const zCapsule3D*)body, c ); }
static zMat3D *_zShape3DCapsuleBaryInertiaMass(const void *body, double mass, zMat3D *i){
  return zCapsule3DBaryInertiaMass( (const zCapsule3D*)body, mass, i ); }
static zMat3D *_zShape3DCapsuleBaryInertia(const void *body, double density, zMat3D *i){
  return zCapsule3DBaryInertia( (const zCapsule3D*)body, density, i ); }
static zPH3D *_zShape3DCapsuleToPH(const void *body, zPH3D *ph){
  return zCapsule3DToPH( (const zCapsule3D*)body, ph ); }
static zNURBS3D *_zShape3DCapsuleToNURBS(const void *body, zNURBS3D *nurbs){
  return zCapsule3DToNURBS( (const zCapsule3D*)body, nurbs ); }
static void *_zShape3DCapsuleFromZTK(void *body, ZTK *ztk){
  zCapsule3DInit( (zCapsule3D*)body );
  return _ZTKEvalKey( body, NULL, ztk, __ztk_prp_shape_capsule ); }
static void _zShape3DCapsuleFPrintZTK(FILE *fp, const void *body){
  zCapsule3DFPrintZTK( fp, (const zCapsule3D*)body ); }

zShape3DCom zeo_shape3d_capsule_com = {
  "capsule",
  _zShape3DCapsuleInit,
  _zShape3DCapsuleAlloc,
  _zShape3DCapsuleClone,
  _zShape3DCapsuleMirror,
  _zShape3DCapsuleDestroy,
  _zShape3DCapsuleXform,
  _zShape3DCapsuleXformInv,
  _zShape3DCapsuleClosest,
  _zShape3DCapsuleDistFromPoint,
  _zShape3DCapsuleSignedDistFromPoint,
  _zShape3DCapsulePointIsInside,
  _zShape3DCapsuleVolume,
  _zShape3DCapsuleBarycenter,
  _zShape3DCapsuleBaryInertiaMass,
  _zShape3DCapsuleBaryInertia,
  _zShape3DCapsuleToPH,
  _zShape3DCapsuleToNURBS,
  _zShape3DCapsuleFromZTK,
  _zShape3DCapsuleFPrintZTK,
};

/* create a 3D shape as a capsule. */
zShape3D *zShape3DCapsuleCreate(zShape3D *shape, const zVec3D *center1, const zVec3D *center2, double radius, int div)
{
  zShape3DInit( shape );
  if( !( shape->body = zCapsule3DAlloc() ) ) return NULL;
  zCapsule3DCreate( zShape3DCapsule(shape), center1, center2, radius, div );
  shape->com = &zeo_shape3d_capsule_com;
  return shape;
}

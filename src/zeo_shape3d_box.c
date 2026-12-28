/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_shape3d_box - 3D shapes: box.
 */

#include <zeo/zeo_shape3d.h>

#define __zBox3DToPH_tri(p,i,i1,i2,i3,i4) do{\
  zTri3DCreate( zPH3DFace(p,i),   zPH3DVert(p,i1), zPH3DVert(p,i2), zPH3DVert(p,i3) );\
  zTri3DCreate( zPH3DFace(p,i+1), zPH3DVert(p,i1), zPH3DVert(p,i3), zPH3DVert(p,i4) );\
} while(0)

/* convert a box to a polyhedron. */
zPH3D* zBox3DToPH(const zBox3D *box, zPH3D *ph)
{
  int i;

  if( !zPH3DAlloc( ph, 8, 12 ) ) return NULL;
  for( i=0; i<8; i++ )
    zBox3DVert( box, i, zPH3DVert(ph,i) );
  __zBox3DToPH_tri( ph, 0, 0, 1, 2, 3 );
  __zBox3DToPH_tri( ph, 2, 0, 4, 5, 1 );
  __zBox3DToPH_tri( ph, 4, 1, 5, 6, 2 );
  __zBox3DToPH_tri( ph, 6, 2, 6, 7, 3 );
  __zBox3DToPH_tri( ph, 8, 0, 3, 7, 4 );
  __zBox3DToPH_tri( ph,10, 7, 6, 5, 4 );
  return ph;
}

/* convert a box to a NURBS surface. */
zNURBS3D *zBox3DToNURBS(const zBox3D *box, zNURBS3D *nurbs)
{
  const double uknot[] = { 0, 0, 1, 2, 3, 3 };
  const double vknot[] = { 0, 0, 1, 2, 3, 4, 4 };
  int i;

  if( !zNURBS3DAlloc( nurbs, 4, 5, 1, 1 ) ) return NULL;
  for( i=0; i<5; i++ ){
    zVec3DCat( zBox3DCenter(box), 0.5*zBox3DHeight(box), zBox3DAxis(box,zZ), zNURBS3DCP(nurbs,0,i) );
    zBox3DVert( box, i%4,   zNURBS3DCP(nurbs,1,i) );
    zBox3DVert( box, i%4+4, zNURBS3DCP(nurbs,2,i) );
    zVec3DCat( zBox3DCenter(box),-0.5*zBox3DHeight(box), zBox3DAxis(box,zZ), zNURBS3DCP(nurbs,3,i) );
  }
  for( i=0; i<zNURBS3DKnotNum(nurbs,0); i++ ) zNURBS3DSetKnot( nurbs, 0, i, uknot[i] );
  for( i=0; i<zNURBS3DKnotNum(nurbs,1); i++ ) zNURBS3DSetKnot( nurbs, 1, i, vknot[i] );
  return nurbs;
}

/* parse ZTK format */

static zVec3D *_zBox3DAxisFromZTK(zBox3D *box, int i0, int i1, int i2, ZTK *ztk)
{
  if( ZTKValCmp( ztk, "auto" ) )
    zVec3DOuterProd( zBox3DAxis(box,i1), zBox3DAxis(box,i2), zBox3DAxis(box,i0) );
  else
    zVec3DFromZTK( zBox3DAxis(box,i0), ztk );
  zVec3DNormalizeDRC( zBox3DAxis(box,i0), 0 );
  return zBox3DAxis(box,i0);
}

static void *_zBox3DCenterFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  return zVec3DFromZTK( zBox3DCenter((zBox3D*)obj), ztk ) ? obj : NULL; }
static void *_zBox3DAxisXFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  _zBox3DAxisFromZTK( (zBox3D*)obj, 0, 1, 2, ztk );
  return obj; }
static void *_zBox3DAxisYFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  _zBox3DAxisFromZTK( (zBox3D*)obj, 1, 2, 0, ztk );
  return obj; }
static void *_zBox3DAxisZFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  _zBox3DAxisFromZTK( (zBox3D*)obj, 2, 0, 1, ztk );
  return obj; }
static void *_zBox3DDepthFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  zBox3DDepth((zBox3D*)obj) = ZTKDouble(ztk);
  return obj; }
static void *_zBox3DWidthFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  zBox3DWidth((zBox3D*)obj) = ZTKDouble(ztk);
  return obj; }
static void *_zBox3DHeightFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  zBox3DHeight((zBox3D*)obj) = ZTKDouble(ztk);
  return obj; }

static bool _zBox3DCenterFPrintZTK(FILE *fp, int i, const void *obj){
  zVec3DFPrint( fp, zBox3DCenter((zBox3D*)obj) );
  return true; }
static bool _zBox3DAxisXFPrintZTK(FILE *fp, int i, const void *obj){
  zVec3DFPrint( fp, zBox3DAxis((zBox3D*)obj,zX) );
  return true; }
static bool _zBox3DAxisYFPrintZTK(FILE *fp, int i, const void *obj){
  zVec3DFPrint( fp, zBox3DAxis((zBox3D*)obj,zY) );
  return true; }
static bool _zBox3DAxisZFPrintZTK(FILE *fp, int i, const void *obj){
  zVec3DFPrint( fp, zBox3DAxis((zBox3D*)obj,zZ) );
  return true; }
static bool _zBox3DDepthFPrintZTK(FILE *fp, int i, const void *obj){
  fprintf( fp, "%.10g\n", zBox3DDepth((zBox3D*)obj) );
  return true; }
static bool _zBox3DWidthFPrintZTK(FILE *fp, int i, const void *obj){
  fprintf( fp, "%.10g\n", zBox3DWidth((zBox3D*)obj) );
  return true; }
static bool _zBox3DHeightFPrintZTK(FILE *fp, int i, const void *obj){
  fprintf( fp, "%.10g\n", zBox3DHeight((zBox3D*)obj) );
  return true; }

static const ZTKPrp __ztk_prp_shape_box[] = {
  { ZTK_KEY_ZEO_SHAPE3D_CENTER, 1, _zBox3DCenterFromZTK, _zBox3DCenterFPrintZTK },
  { ZTK_KEY_ZEO_SHAPE3D_AX,     1, _zBox3DAxisXFromZTK, _zBox3DAxisXFPrintZTK },
  { ZTK_KEY_ZEO_SHAPE3D_AY,     1, _zBox3DAxisYFromZTK, _zBox3DAxisYFPrintZTK },
  { ZTK_KEY_ZEO_SHAPE3D_AZ,     1, _zBox3DAxisZFromZTK, _zBox3DAxisZFPrintZTK },
  { ZTK_KEY_ZEO_SHAPE3D_DEPTH,  1, _zBox3DDepthFromZTK, _zBox3DDepthFPrintZTK },
  { ZTK_KEY_ZEO_SHAPE3D_WIDTH,  1, _zBox3DWidthFromZTK, _zBox3DWidthFPrintZTK },
  { ZTK_KEY_ZEO_SHAPE3D_HEIGHT, 1, _zBox3DHeightFromZTK, _zBox3DHeightFPrintZTK },
};

/* print a 3D box out to a file in a ZTK format. */
void zBox3DFPrintZTK(FILE *fp, const zBox3D *box)
{
  _ZTKPrpKeyFPrint( fp, (void *)box, __ztk_prp_shape_box );
}

/* methods for abstraction */

static void *_zShape3DBoxInit(void *body){
  return zBox3DInit( (zBox3D*)body ); }
static void *_zShape3DBoxAlloc(void){
  return zBox3DAlloc(); }
static void *_zShape3DBoxClone(const void *src){
  zBox3D *cln;
  return ( cln = (zBox3D*)zBox3DAlloc() ) ? zBox3DCopy( (const zBox3D*)src, cln ) : NULL; }
static void *_zShape3DBoxMirror(const void *src, zAxis axis){
  zBox3D *mrr;
  return ( mrr = zBox3DAlloc() ) ? zBox3DMirror( (const zBox3D*)src, mrr, axis ) : NULL; }
static void _zShape3DBoxDestroy(void *body){}
static void *_zShape3DBoxXform(const void *src, const zFrame3D *f, void *dest){
  return zBox3DXform( (const zBox3D*)src, f, (zBox3D*)dest ); }
static void *_zShape3DBoxXformInv(const void *src, const zFrame3D *f, void *dest){
  return zBox3DXformInv( (const zBox3D*)src, f, (zBox3D*)dest ); }
static double _zShape3DBoxClosest(const void *body, const zVec3D *p, zVec3D *cp){
  return zBox3DClosest( (const zBox3D*)body, p, cp ); }
static double _zShape3DBoxSignedClosest(const void *body, const zVec3D *p, zVec3D *cp){
  return zBox3DSignedClosest( (const zBox3D*)body, p, cp ); }
static double _zShape3DBoxDistFromPoint(const void *body, const zVec3D *p){
  return zBox3DDistFromPoint( (const zBox3D*)body, p ); }
static double _zShape3DBoxSignedDistFromPoint(const void *body, const zVec3D *p){
  return zBox3DSignedDistFromPoint( (const zBox3D*)body, p ); }
static bool _zShape3DBoxPointIsInside(const void *body, const zVec3D *p, double margin){
  return zBox3DPointIsInside( (const zBox3D*)body, p, margin ); }
static double _zShape3DBoxVolume(const void *body){
  return zBox3DVolume( (const zBox3D*)body ); }
static zVec3D *_zShape3DBoxBarycenter(const void *body, zVec3D *c){
  zVec3DCopy( zBox3DCenter((const zBox3D*)body), c ); return c; }
static zMat3D *_zShape3DBoxBaryInertiaMass(const void *body, double mass, zMat3D *i){
  return zBox3DBaryInertiaMass( (const zBox3D*)body, mass, i ); }
static zMat3D *_zShape3DBoxBaryInertia(const void *body, double density, zMat3D *i){
  return zBox3DBaryInertia( (const zBox3D*)body, density, i ); }
static zPH3D *_zShape3DBoxToPH(const void *body, zPH3D *ph){
  return zBox3DToPH( (const zBox3D*)body, ph ); }
static zNURBS3D *_zShape3DBoxToNURBS(const void *body, zNURBS3D *nurbs){
  return zBox3DToNURBS( (const zBox3D*)body, nurbs ); }
static void *_zShape3DBoxFromZTK(void *body, ZTK *ztk){
  zBox3DInit( (zBox3D*)body );
  return _ZTKEvalKey( body, NULL, ztk, __ztk_prp_shape_box ); }
static void _zShape3DBoxFPrintZTK(FILE *fp, const void *body){
  zBox3DFPrintZTK( fp, (const zBox3D*)body ); }

zShape3DCom zeo_shape3d_box_com = {
  "box",
  _zShape3DBoxInit,
  _zShape3DBoxAlloc,
  _zShape3DBoxClone,
  _zShape3DBoxMirror,
  _zShape3DBoxDestroy,
  _zShape3DBoxXform,
  _zShape3DBoxXformInv,
  _zShape3DBoxClosest,
  _zShape3DBoxSignedClosest,
  _zShape3DBoxDistFromPoint,
  _zShape3DBoxSignedDistFromPoint,
  _zShape3DBoxPointIsInside,
  _zShape3DBoxVolume,
  _zShape3DBoxBarycenter,
  _zShape3DBoxBaryInertiaMass,
  _zShape3DBoxBaryInertia,
  _zShape3DBoxToPH,
  _zShape3DBoxToNURBS,
  _zShape3DBoxFromZTK,
  _zShape3DBoxFPrintZTK,
};

/* create a 3D shape as a box. */
zShape3D *zShape3DBoxCreate(zShape3D *shape, const zVec3D *center, const zVec3D *ax, const zVec3D *ay, const zVec3D *az, double depth, double width, double height)
{
  zShape3DInit( shape );
  if( !( shape->body = zBox3DAlloc() ) ) return NULL;
  if( !zBox3DCreate( zShape3DBox(shape), center, ax, ay, az, depth, width, height ) ){
    zFree( shape->body );
    return NULL;
  }
  shape->com = &zeo_shape3d_box_com;
  return shape;
}

/* create a 3D shape as an axis-aligned box. */
zShape3D *zShape3DBoxCreateAlign(zShape3D *shape, const zVec3D *center, double depth, double width, double height)
{
  zShape3DInit( shape );
  if( !( shape->body = zBox3DAlloc() ) ) return NULL;
  zBox3DCreateAlign( zShape3DBox(shape), center, depth, width, height );
  shape->com = &zeo_shape3d_box_com;
  return shape;
}

/* create a 3D shape as a box by referring an axis-aligned box. */
zShape3D *zShape3DBoxCreateFromAABox(zShape3D *shape, const zAABox3D *aabox)
{
  zVec3D center;

  zAABox3DCenter( aabox, &center );
  return zShape3DBoxCreateAlign( shape, &center, zAABox3DDepth(aabox), zAABox3DWidth(aabox), zAABox3DHeight(aabox) );
}

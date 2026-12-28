/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_shape3d_nurbs - 3D shapes: NURBS (for class abstraction).
 */

#include <zeo/zeo_shape3d.h>

/* methods for abstraction of zNURBS3D */

static void *_zShape3DNURBSInit(void *body){
  return zNURBS3DInit( (zNURBS3D*)body ); }
static void *_zShape3DNURBSAlloc(void){
  zNURBS3D *nurbs;
  if( !( nurbs = zAlloc( zNURBS3D, 1 ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  return nurbs;
}
static void *_zShape3DNURBSClone(const void *src){
  zNURBS3D *cln;
  if( !( cln = (zNURBS3D*)_zShape3DNURBSAlloc() ) ) return NULL;
  if( !zNURBS3DClone( (const zNURBS3D*)src, cln ) ) zFree( cln );
  return cln; }
static void *_zShape3DNURBSMirror(const void *src, zAxis axis){
  zNURBS3D *mrr;
  if( !( mrr = (zNURBS3D*)_zShape3DNURBSAlloc() ) ) return NULL;
  if( !zNURBS3DMirror( (const zNURBS3D*)src, mrr, axis ) ) zFree( mrr );
  return mrr; }
static void _zShape3DNURBSDestroy(void *body){
  zNURBS3DDestroy( (zNURBS3D*)body ); }
static void *_zShape3DNURBSXform(const void *src, const zFrame3D *f, void *dest){
  return zNURBS3DXform( (const zNURBS3D*)src, f, (zNURBS3D*)dest ); }
static void *_zShape3DNURBSXformInv(const void *src, const zFrame3D *f, void *dest){
  return zNURBS3DXformInv( (const zNURBS3D*)src, f, (zNURBS3D*)dest ); }
static double _zShape3DNURBSClosest(const void *body, const zVec3D *p, zVec3D *cp){
  return zNURBS3DClosest( (const zNURBS3D*)body, p, cp, NULL, NULL ); }
static double _zShape3DNURBSSignedClosest(const void *body, const zVec3D *p, zVec3D *cp){
  return zNURBS3DSignedClosest( (const zNURBS3D*)body, p, cp, NULL, NULL ); }
static double _zShape3DNURBSDistFromPoint(const void *body, const zVec3D *p){
  return zNURBS3DDistFromPoint( (const zNURBS3D*)body, p ); }
static double _zShape3DNURBSSignedDistFromPoint(const void *body, const zVec3D *p){
  return zNURBS3DSignedDistFromPoint( (const zNURBS3D*)body, p ); }

/* dummy functions */
static bool _zShape3DNURBSPointIsInside(const void *body, const zVec3D *p, double margin){
  return zNURBS3DPointIsInside( (const zNURBS3D*)body, p, margin ); }
static double _zShape3DNURBSVolume(const void *body){
  return 0; }
static zVec3D *_zShape3DNURBSBarycenter(const void *body, zVec3D *c){
  return NULL; }
static zMat3D *_zShape3DNURBSBaryInertiaMass(const void *body, double mass, zMat3D *i){
  return NULL; }
static zMat3D *_zShape3DNURBSBaryInertia(const void *body, double density, zMat3D *i){
  return NULL; }

static zPH3D *_zShape3DNURBSToPH(const void *body, zPH3D *ph){
  return zNURBS3DToPH( (const zNURBS3D*)body, ph ); }
static zNURBS3D *_zShape3DNURBSToNURBS(const void *body, zNURBS3D *nurbs){
  return zNURBS3DClone( (const zNURBS3D*)body, nurbs ); }
static void *_zShape3DNURBSFromZTK(void *body, ZTK *ztk){
  return zNURBS3DFromZTK( (zNURBS3D*)body, ztk ); }
static void _zShape3DNURBSFPrintZTK(FILE *fp, const void *body){
  zNURBS3DFPrintZTK( fp, (const zNURBS3D*)body ); }

zShape3DCom zeo_shape3d_nurbs_com = {
  "nurbs",
  _zShape3DNURBSInit,
  _zShape3DNURBSAlloc,
  _zShape3DNURBSClone,
  _zShape3DNURBSMirror,
  _zShape3DNURBSDestroy,
  _zShape3DNURBSXform,
  _zShape3DNURBSXformInv,
  _zShape3DNURBSClosest,
  _zShape3DNURBSSignedClosest,
  _zShape3DNURBSDistFromPoint,
  _zShape3DNURBSSignedDistFromPoint,
  _zShape3DNURBSPointIsInside,
  _zShape3DNURBSVolume,
  _zShape3DNURBSBarycenter,
  _zShape3DNURBSBaryInertiaMass,
  _zShape3DNURBSBaryInertia,
  _zShape3DNURBSToPH,
  _zShape3DNURBSToNURBS,
  _zShape3DNURBSFromZTK,
  _zShape3DNURBSFPrintZTK,
};

/* allocate memory for NURBS stored in a 3D shape. */
zShape3D *zShape3DNURBSAlloc(zShape3D *shape, int size1, int size2, int dim1, int dim2)
{
  zShape3DInit( shape );
  if( !( shape->body = _zShape3DNURBSAlloc() ) ) return NULL;
  if( !zNURBS3DAlloc( zShape3DNURBS(shape), size1, size2, dim1, dim2 ) ){
    zFree( shape->body );
    return NULL;
  }
  shape->com = &zeo_shape3d_nurbs_com;
  return shape;
}

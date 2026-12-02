/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_render_optic - rendering: optical properties
 */

#include <zeo/zeo_render_optic.h>

/* ********************************************************** */
/* CLASS: zOpticalInfo
 * class for the optical characteristic parameter set
 * ********************************************************** */

/* create a set of optical parameters. */
zOpticalInfo *zOpticalInfoCreate(zOpticalInfo *oi, float ar, float ag, float ab, float dr, float dg, float db, float sr, float sg, float sb, double esr, double shininess, double opacity, char *name)
{
  zNameSet( oi, name );
  zRGBSet( &oi->ambient, ar, ag, ab );
  zRGBSet( &oi->diffuse, dr, dg, db );
  zRGBSet( &oi->specular, sr, sg, sb );
  oi->esr = esr;
  oi->shininess = shininess;
  oi->opacity = opacity;
  return oi;
}

/* copy a set of optical parameters. */
zOpticalInfo *zOpticalInfoCopy(const zOpticalInfo *src, zOpticalInfo *dest)
{
  zRGBCopy( &src->ambient, &dest->ambient );
  zRGBCopy( &src->diffuse, &dest->diffuse );
  zRGBCopy( &src->specular, &dest->specular );
  dest->esr = src->esr;
  dest->shininess = src->shininess;
  dest->opacity = src->opacity;
  return dest;
}

/* clone a set of optical parameters. */
zOpticalInfo *zOpticalInfoClone(const zOpticalInfo *src, zOpticalInfo *dest)
{
  return zNameSet( dest, zName(src) ) ?
    zOpticalInfoCopy( src, dest ) : NULL;
}

/* multiply a set of optical parameters to another. */
zOpticalInfo *zOpticalInfoMul(const zOpticalInfo *oi1, const zOpticalInfo *oi2, zOpticalInfo *oi)
{
  zRGBMul( &oi1->ambient, &oi2->ambient, &oi->ambient );
  zRGBMul( &oi1->diffuse, &oi2->diffuse, &oi->diffuse );
  zRGBMul( &oi1->specular, &oi2->specular, &oi->specular );
  oi->esr = oi1->esr * oi2->esr;
  oi->shininess = oi1->shininess * oi2->shininess;
  oi->opacity = oi1->opacity * oi2->opacity;
  return oi;
}

/* blend a pair of sets of optical parameters at a given ratio. */
zOpticalInfo *zOpticalInfoBlend(const zOpticalInfo *oi1, const zOpticalInfo *oi2, double ratio, zOpticalInfo *oi, char *name)
{
  double rn;

  ratio = _zLimit( ratio, 0, 1 );
  zNameSet( oi, name );
  zRGBBlend( &oi1->ambient, &oi2->ambient, ratio, &oi->ambient );
  zRGBBlend( &oi1->diffuse, &oi2->diffuse, ratio, &oi->diffuse );
  zRGBBlend( &oi1->specular, &oi2->specular, ratio, &oi->specular );
  rn = 1 - ratio;
  oi->esr = ratio*oi1->esr + rn*oi2->esr;
  oi->shininess = ratio*oi1->shininess + rn*oi2->shininess;
  oi->opacity = ratio*oi1->opacity + rn*oi2->opacity;
  return oi;
}

/* parsing a ZTK format. */

static void *_zOpticalInfoNameFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  zNameSet( (zOpticalInfo *)obj, ZTKVal(ztk) );
  return zNamePtr((zOpticalInfo *)obj) ? obj : NULL; }
static void *_zOpticalInfoAmbientFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  zRGBFromZTK( &((zOpticalInfo*)obj)->ambient, ztk );
  return obj; }
static void *_zOpticalInfoDiffuseFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  zRGBFromZTK( &((zOpticalInfo*)obj)->diffuse, ztk );
  return obj; }
static void *_zOpticalInfoSpecularFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  zRGBFromZTK( &((zOpticalInfo*)obj)->specular, ztk );
  return obj; }
static void *_zOpticalInfoESRFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  ((zOpticalInfo*)obj)->esr = ZTKDouble(ztk);
  return obj; }
static void *_zOpticalInfoShininessFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  ((zOpticalInfo*)obj)->shininess = ZTKDouble(ztk);
  return obj; }
static void *_zOpticalInfoOpacityFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  ((zOpticalInfo*)obj)->opacity = ZTKDouble(ztk);
  return obj; }

static bool _zOpticalInfoNameFPrintZTK(FILE *fp, int i, const void *obj){
  fprintf( fp, "%s\n", zName((zOpticalInfo*)obj) );
  return true; }
static bool _zOpticalInfoAmbientFPrintZTK(FILE *fp, int i, const void *obj){
  zRGBFPrint( fp, &((zOpticalInfo*)obj)->ambient );
  return true; }
static bool _zOpticalInfoDiffuseFPrintZTK(FILE *fp, int i, const void *obj){
  zRGBFPrint( fp, &((zOpticalInfo*)obj)->diffuse );
  return true; }
static bool _zOpticalInfoSpecularFPrintZTK(FILE *fp, int i, const void *obj){
  zRGBFPrint( fp, &((zOpticalInfo*)obj)->specular );
  return true; }
static bool _zOpticalInfoESRFPrintZTK(FILE *fp, int i, const void *obj){
  if( zIsTiny( ((zOpticalInfo*)obj)->esr ) ) return false;
  fprintf( fp, "%.10g\n", ((zOpticalInfo*)obj)->esr );
  return true; }
static bool _zOpticalInfoShininessFPrintZTK(FILE *fp, int i, const void *obj){
  if( zIsTiny( ((zOpticalInfo*)obj)->shininess ) ) return false;
  fprintf( fp, "%.10g\n", ((zOpticalInfo*)obj)->shininess );
  return true; }
static bool _zOpticalInfoOpacityFPrintZTK(FILE *fp, int i, const void *obj){
  if( zIsTiny( 1.0 - ((zOpticalInfo*)obj)->opacity ) ) return false;
  fprintf( fp, "%.10g\n", ((zOpticalInfo*)obj)->opacity );
  return true; }

static const ZTKPrp __ztk_prp_optic[] = {
  { ZTK_KEY_ZEO_OPTIC_NAME,     1, _zOpticalInfoNameFromZTK, _zOpticalInfoNameFPrintZTK },
  { ZTK_KEY_ZEO_OPTIC_AMBIENT,  1, _zOpticalInfoAmbientFromZTK, _zOpticalInfoAmbientFPrintZTK },
  { ZTK_KEY_ZEO_OPTIC_DIFFUSE,  1, _zOpticalInfoDiffuseFromZTK, _zOpticalInfoDiffuseFPrintZTK },
  { ZTK_KEY_ZEO_OPTIC_SPECULAR, 1, _zOpticalInfoSpecularFromZTK, _zOpticalInfoSpecularFPrintZTK },
  { ZTK_KEY_ZEO_OPTIC_ESR,      1, _zOpticalInfoESRFromZTK, _zOpticalInfoESRFPrintZTK },
  { ZTK_KEY_ZEO_OPTIC_SHININESS,1, _zOpticalInfoShininessFromZTK, _zOpticalInfoShininessFPrintZTK },
  { ZTK_KEY_ZEO_OPTIC_OPACITY,  1, _zOpticalInfoOpacityFromZTK, _zOpticalInfoOpacityFPrintZTK },
  { ZTK_KEY_ZEO_OPTIC_ALPHA,    1, _zOpticalInfoOpacityFromZTK, NULL }, /* alias of opacity only for reading */
};

/* read an optical info from a ZTK format processor. */
zOpticalInfo *zOpticalInfoFromZTK(zOpticalInfo *oi, ZTK *ztk)
{
  zOpticalInfoInit( oi );
  return (zOpticalInfo *)_ZTKEvalKey( oi, NULL, ztk, __ztk_prp_optic );
}

/* add an optical info to a ZTK format processor. */
ZTK *zOpticalInfoToZTK(const zOpticalInfo *oi, ZTK *ztk)
{
  if( !ZTKAddKey( ztk, ZTK_KEY_ZEO_OPTIC_NAME ) ) return NULL;
  if( !ZTKAddVal( ztk, zName(oi) ) ) return NULL;
  if( !zRGBIsZero( &oi->ambient ) ){
    if( !ZTKAddKey( ztk, ZTK_KEY_ZEO_OPTIC_AMBIENT ) ) return NULL;
    if( !zRGBToZTK( &oi->ambient, ztk ) ) return NULL;
  }
  if( !zRGBIsZero( &oi->diffuse ) ){
    if( !ZTKAddKey( ztk, ZTK_KEY_ZEO_OPTIC_DIFFUSE ) ) return NULL;
    if( !zRGBToZTK( &oi->diffuse, ztk ) ) return NULL;
  }
  if( !zRGBIsZero( &oi->specular ) ){
    if( !ZTKAddKey( ztk, ZTK_KEY_ZEO_OPTIC_SPECULAR ) ) return NULL;
    if( !zRGBToZTK( &oi->specular, ztk ) ) return NULL;
  }
  if( !zIsTiny( oi->esr ) ){
    if( !ZTKAddKey( ztk, ZTK_KEY_ZEO_OPTIC_ESR ) ) return NULL;
    if( !ZTKAddDouble( ztk, oi->esr ) ) return NULL;
  }
  if( !zIsTiny( oi->shininess ) ){
    if( !ZTKAddKey( ztk, ZTK_KEY_ZEO_OPTIC_SHININESS ) ) return NULL;
    if( !ZTKAddDouble( ztk, oi->shininess ) ) return NULL;
  }
  if( !zIsTiny( 1.0 - oi->opacity ) ){ /* omitted if opaque */
    if( !ZTKAddKey( ztk, ZTK_KEY_ZEO_OPTIC_OPACITY ) ) return NULL;
    if( !ZTKAddDouble( ztk, oi->opacity ) ) return NULL;
  }
  return ztk;
}

/* print information of the optical parameter set out to a file. */
void zOpticalInfoFPrintZTK(FILE *fp, const zOpticalInfo *oi)
{
  _ZTKPrpKeyFPrint( fp, (void *)oi, __ztk_prp_optic );
  fprintf( fp, "\n" );
}

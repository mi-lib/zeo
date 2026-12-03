/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_render_optic - rendering: optical properties
 */

#include <zeo/zeo_render_optic.h>

/* create a set of optical parameters. */
zOpticalInfo *zOpticalInfoCreate(zOpticalInfo *oi, float ar, float ag, float ab, float dr, float dg, float db, float sr, float sg, float sb, double roughness, double opacity, char *name)
{
  zNameSet( oi, name );
  zOpticalInfoSetAmbient( oi, ar, ag, ab );
  zOpticalInfoSetDiffuse( oi, dr, dg, db );
  zOpticalInfoSetSpecular( oi, sr, sg, sb );
  zOpticalInfoSetReflectivity( oi, 0, 0, 0 );
  zOpticalInfoSetRoughness( oi, roughness );
  zOpticalInfoSetOpacity( oi, opacity );
  zOpticalInfoSetTransmission( oi, 0 );
  zOpticalInfoSetIOR( oi, 1 );
  return oi;
}

/* copy a set of optical parameters. */
zOpticalInfo *zOpticalInfoCopy(const zOpticalInfo *src, zOpticalInfo *dest)
{
  zRGBCopy( &src->ambient, &dest->ambient );
  zRGBCopy( &src->diffuse, &dest->diffuse );
  zRGBCopy( &src->specular, &dest->specular );
  zRGBCopy( &src->reflectivity, &dest->reflectivity );
  dest->roughness = src->roughness;
  dest->opacity = src->opacity;
  dest->transmission = src->transmission;
  dest->ior = src->ior;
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
  zRGBMul( &oi1->reflectivity, &oi2->reflectivity, &oi->reflectivity );
  oi->roughness = oi1->roughness * oi2->roughness;
  oi->opacity = oi1->opacity * oi2->opacity;
  oi->transmission = oi1->transmission * oi2->transmission;
  oi->ior = oi1->ior * oi2->ior;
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
  zRGBBlend( &oi1->reflectivity, &oi2->reflectivity, ratio, &oi->reflectivity );
  rn = 1 - ratio;
  oi->roughness = ratio*oi1->roughness + rn*oi2->roughness;
  oi->opacity = ratio*oi1->opacity + rn*oi2->opacity;
  oi->transmission = ratio*oi1->transmission + rn*oi2->transmission;
  oi->ior = ratio*oi1->ior + rn*oi2->ior;
  return oi;
}

/* convert the shininess to the roughness. */
double zShininessToRoughness(double shininess)
{
  return pow( 2 / ( _zMax( shininess, 0 ) + 2 ), 0.25 );
}

/* convert the roughness to the shininess. */
double zRoughnessToShininess(double roughness)
{
  double r2;

  if( zIsTiny( ( r2 = roughness*roughness ) ) ) return HUGE_VAL;
  return 2 / ( r2*r2 ) - 2;
}

/* convert the index of refraction to the reflectivity. */
double zIORToReflectivity(double ior)
{
  double r;

  if( ior < 1 ) ior = 1;
  r = ( ior - 1 ) / ( ior + 1 );
  return r * r;
}

/* convert the reflectivity to the index of refraction. */
double zReflectivityToIOR(double reflectivity)
{
  double r;

  if( reflectivity >= 1 ) return HUGE_VAL;
  r = sqrt( _zMax( reflectivity, 0 ) );
  return ( 1 + r ) / ( 1 - r );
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
static void *_zOpticalInfoReflectivityFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  if( strcmp( ZTKVal(ztk), "auto" ) == 0 )
    *(bool*)arg = true; /* computed from the index of refraction later */
  else
    zRGBFromZTK( &((zOpticalInfo*)obj)->reflectivity, ztk );
  return obj; }
static void *_zOpticalInfoRoughnessFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  zOpticalInfoSetRoughness( (zOpticalInfo*)obj, ZTKDouble(ztk) );
  return obj; }
static void *_zOpticalInfoShininessFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  zOpticalInfoSetShininess( (zOpticalInfo*)obj, ZTKDouble(ztk) );
  return obj; }
static void *_zOpticalInfoOpacityFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  zOpticalInfoSetOpacity( (zOpticalInfo*)obj, ZTKDouble(ztk) );
  return obj; }
static void *_zOpticalInfoTransmissionFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  zOpticalInfoSetTransmission( (zOpticalInfo*)obj, ZTKDouble(ztk) );
  return obj; }
static void *_zOpticalInfoIORFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  zOpticalInfoSetIOR( (zOpticalInfo*)obj, ZTKDouble(ztk) );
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
static bool _zOpticalInfoReflectivityFPrintZTK(FILE *fp, int i, const void *obj){
  if( zRGBIsZero( &((zOpticalInfo*)obj)->reflectivity ) ) return false;
  zRGBFPrint( fp, &((zOpticalInfo*)obj)->reflectivity );
  return true; }
static bool _zOpticalInfoRoughnessFPrintZTK(FILE *fp, int i, const void *obj){
  if( zIsTiny( 1.0 - ((zOpticalInfo*)obj)->roughness ) ) return false;
  fprintf( fp, "%.10g\n", ((zOpticalInfo*)obj)->roughness );
  return true; }
static bool _zOpticalInfoOpacityFPrintZTK(FILE *fp, int i, const void *obj){
  if( zIsTiny( 1.0 - ((zOpticalInfo*)obj)->opacity ) ) return false;
  fprintf( fp, "%.10g\n", ((zOpticalInfo*)obj)->opacity );
  return true; }
static bool _zOpticalInfoTransmissionFPrintZTK(FILE *fp, int i, const void *obj){
  if( zIsTiny( ((zOpticalInfo*)obj)->transmission ) ) return false;
  fprintf( fp, "%.10g\n", ((zOpticalInfo*)obj)->transmission );
  return true; }
static bool _zOpticalInfoIORFPrintZTK(FILE *fp, int i, const void *obj){
  if( zIsTiny( ((zOpticalInfo*)obj)->ior - 1.0 ) ) return false;
  fprintf( fp, "%.10g\n", ((zOpticalInfo*)obj)->ior );
  return true; }

static const ZTKPrp __ztk_prp_optic[] = {
  { ZTK_KEY_ZEO_OPTIC_NAME,     1, _zOpticalInfoNameFromZTK, _zOpticalInfoNameFPrintZTK },
  { ZTK_KEY_ZEO_OPTIC_AMBIENT,  1, _zOpticalInfoAmbientFromZTK, _zOpticalInfoAmbientFPrintZTK },
  { ZTK_KEY_ZEO_OPTIC_DIFFUSE,  1, _zOpticalInfoDiffuseFromZTK, _zOpticalInfoDiffuseFPrintZTK },
  { ZTK_KEY_ZEO_OPTIC_SPECULAR, 1, _zOpticalInfoSpecularFromZTK, _zOpticalInfoSpecularFPrintZTK },
  { ZTK_KEY_ZEO_OPTIC_REFLECTIVITY, 1, _zOpticalInfoReflectivityFromZTK, _zOpticalInfoReflectivityFPrintZTK },
  { ZTK_KEY_ZEO_OPTIC_ROUGHNESS,1, _zOpticalInfoRoughnessFromZTK, _zOpticalInfoRoughnessFPrintZTK },
  { ZTK_KEY_ZEO_OPTIC_SHININESS,1, _zOpticalInfoShininessFromZTK, NULL }, /* converted to roughness only for reading */
  { ZTK_KEY_ZEO_OPTIC_OPACITY,  1, _zOpticalInfoOpacityFromZTK, _zOpticalInfoOpacityFPrintZTK },
  { ZTK_KEY_ZEO_OPTIC_ALPHA,    1, _zOpticalInfoOpacityFromZTK, NULL }, /* alias of opacity only for reading */
  { ZTK_KEY_ZEO_OPTIC_TRANSMISSION, 1, _zOpticalInfoTransmissionFromZTK, _zOpticalInfoTransmissionFPrintZTK },
  { ZTK_KEY_ZEO_OPTIC_IOR,      1, _zOpticalInfoIORFromZTK, _zOpticalInfoIORFPrintZTK },
};

/* read an optical info from a ZTK format processor. */
zOpticalInfo *zOpticalInfoFromZTK(zOpticalInfo *oi, ZTK *ztk)
{
  bool auto_reflectivity = false;
  double f0;

  zOpticalInfoInit( oi );
  if( !_ZTKEvalKey( oi, &auto_reflectivity, ztk, __ztk_prp_optic ) ) return NULL;
  if( auto_reflectivity ){ /* computed after all keys are read, since ior may follow */
    f0 = zIORToReflectivity( oi->ior );
    zOpticalInfoSetReflectivity( oi, f0, f0, f0 );
  }
  return oi;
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
  if( !zRGBIsZero( &oi->reflectivity ) ){ /* omitted if no reflection */
    if( !ZTKAddKey( ztk, ZTK_KEY_ZEO_OPTIC_REFLECTIVITY ) ) return NULL;
    if( !zRGBToZTK( &oi->reflectivity, ztk ) ) return NULL;
  }
  if( !zIsTiny( 1.0 - oi->roughness ) ){ /* omitted if fully rough */
    if( !ZTKAddKey( ztk, ZTK_KEY_ZEO_OPTIC_ROUGHNESS ) ) return NULL;
    if( !ZTKAddDouble( ztk, oi->roughness ) ) return NULL;
  }
  if( !zIsTiny( 1.0 - oi->opacity ) ){ /* omitted if opaque */
    if( !ZTKAddKey( ztk, ZTK_KEY_ZEO_OPTIC_OPACITY ) ) return NULL;
    if( !ZTKAddDouble( ztk, oi->opacity ) ) return NULL;
  }
  if( !zIsTiny( oi->transmission ) ){ /* omitted if no transmission */
    if( !ZTKAddKey( ztk, ZTK_KEY_ZEO_OPTIC_TRANSMISSION ) ) return NULL;
    if( !ZTKAddDouble( ztk, oi->transmission ) ) return NULL;
  }
  if( !zIsTiny( oi->ior - 1.0 ) ){ /* omitted if no refraction */
    if( !ZTKAddKey( ztk, ZTK_KEY_ZEO_OPTIC_IOR ) ) return NULL;
    if( !ZTKAddDouble( ztk, oi->ior ) ) return NULL;
  }
  return ztk;
}

/* print information of the optical parameter set out to a file. */
void zOpticalInfoFPrintZTK(FILE *fp, const zOpticalInfo *oi)
{
  _ZTKPrpKeyFPrint( fp, (void *)oi, __ztk_prp_optic );
  fprintf( fp, "\n" );
}

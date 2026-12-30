/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_shape3d - 3D shape
 */

#include <zeo/zeo_shape3d_internal.h>

/* initialize a 3D shape. */
zShape3D *zShape3DInit(zShape3D *shape)
{
  zNameSetPtr( shape, NULL );
  shape->body = NULL;
  shape->com = NULL;
  zShape3DSetOptic( shape, NULL );
  zShape3DSetTexture( shape, NULL );
  return shape;
}

/* check if a 3D shape is empty. */
static bool _zShape3DIsEmpty(const zShape3D *shape)
{
  return !shape || !shape->com || !shape->body;
}

/* assign a method of a 3D shape by referring a string. */
zShape3D *zShape3DQueryAssign(zShape3D *shape, const char *str)
{
  ZEO_SHAPE_COM_ARRAY;
  int k;

  shape->com = NULL;
  for( k=0; _zeo_shape_com[k]; k++ )
    if( strcmp( _zeo_shape_com[k]->typestr, str ) == 0 )
      return ( shape->body = ( shape->com = _zeo_shape_com[k] )->_alloc() ) ? shape : NULL;
  return NULL;
}

/* destroy a 3D shape. */
void zShape3DDestroy(zShape3D *shape)
{
  if( !shape ) return;
  zNameFree( shape );
  if( shape->com && shape->body )
    shape->com->_destroy( shape->body );
  zFree( shape->body );
  shape->com = NULL;
  zShape3DSetOptic( shape, NULL );
  zShape3DSetTexture( shape, NULL );
}

/* clone a 3D shape. */
zShape3D *zShape3DClone(const zShape3D *org, zShape3D *cln, zOpticalInfo *oi)
{
  if( _zShape3DIsEmpty( org ) ){
    ZRUNERROR( ZEO_ERR_SHAPE_EMPTY );
    return NULL;
  }
  if( !zNameSet( cln, zName(org) ) ){
    ZALLOCERROR();
    return NULL;
  }
  if( !( cln->body = ( cln->com = org->com )->_clone( org->body ) ) )
    return NULL;
  zShape3DSetOptic( cln, oi );
  zShape3DSetTexture( cln, zShape3DTexture(org) );
  return cln;
}

/* mirror a 3D shape. */
zShape3D *zShape3DMirror(const zShape3D *src, zShape3D *dest, zAxis axis)
{
  if( _zShape3DIsEmpty( src ) ){
    ZRUNERROR( ZEO_ERR_SHAPE_EMPTY );
    return NULL;
  }
  if( dest->com ){
    ZRUNWARN( ZEO_WARN_SHAPE_INVALID_MIRRORTYPE, dest->com->typestr );
    zShape3DDestroy( dest );
  }
  if( axis < zX || axis > zZ ){
    ZRUNERROR( ZEO_ERR_SHAPE_INVALID_MIRRORAXIS, zAxisStr(axis) );
    return NULL;
  }
  if( !( dest->body = ( dest->com = src->com )->_mirror( src->body, axis ) ) )
    return NULL;
  zShape3DSetOptic( dest, zShape3DOptic(src) );
  zShape3DSetTexture( dest, zShape3DTexture(src) );
  return dest;
}

/* check if two 3D shapes are compatible, namely, if a result of an operation on one can be stored in the
 * other. Both have to be non-empty and of the same type. The numbers of vertices also have to coincide
 * for polyhedra. */
static bool _zShape3DIsCompatible(const zShape3D *src, const zShape3D *dest)
{
  if( _zShape3DIsEmpty( src ) || _zShape3DIsEmpty( dest ) ){
    ZRUNERROR( ZEO_ERR_SHAPE_EMPTY );
    return false;
  }
  if( src->com != dest->com ){
    ZRUNERROR( ZEO_ERR_SHAPE_TYPEMISMATCH, src->com->typestr, dest->com->typestr );
    return false;
  }
  if( src->com == &zeo_shape3d_ph_com && zShape3DVertNum(src) != zShape3DVertNum(dest) ){
    ZRUNERROR( ZEO_ERR_SHAPE_SIZEMISMATCH, zShape3DVertNum(src), zShape3DVertNum(dest) );
    return false;
  }
  return true;
}

/* transform coordinates of a 3D shape. */
zShape3D *zShape3DXform(const zShape3D *src, const zFrame3D *frame, zShape3D *dest)
{
  if( !_zShape3DIsCompatible( src, dest ) ) return NULL;
  return src->com->_xform( src->body, frame, dest->body ) ? dest : NULL;
}

/* inversely transform coordinates of a 3D shape. */
zShape3D *zShape3DXformInv(const zShape3D *src, const zFrame3D *frame, zShape3D *dest)
{
  if( !_zShape3DIsCompatible( src, dest ) ) return NULL;
  return src->com->_xforminv( src->body, frame, dest->body ) ? dest : NULL;
}

/* contiguous vertex of a 3D shape to a point. */
const zVec3D *zShape3DContigVert(const zShape3D *shape, const zVec3D *point, double *distance)
{
  if( _zShape3DIsEmpty( shape ) || shape->com != &zeo_shape3d_ph_com ){
    if( distance ) *distance = HUGE_VAL;
    return NULL;
  }
  return zPH3DContigVert( zShape3DPH(shape), point, distance );
}

/* cylindrical coordinates of a point about the axis of a solid of revolution. */
void _zAxisymCoord3DDecompPoint(_zAxisymCoord3D *coord, const zVec3D *bottom, const zVec3D *top, const zVec3D *point)
{
  zVec3D v;

  _zVec3DSub( top, bottom, &coord->axis );
  coord->l = zVec3DNormalizeDRC( &coord->axis, 0 );
  _zVec3DSub( point, bottom, &v );
  coord->d = _zVec3DInnerProd( &coord->axis, &v );
  _zVec3DCat( &v, -coord->d, &coord->axis, &coord->radvec );
  coord->r = _zVec3DNorm( &coord->radvec );
}

/* move a point in the radial and the axial directions of a solid of revolution.
 * The radial component vector of a point close to the axis consists of the rounding error, and is not
 * necessarily perpendicular to the axis. */
zVec3D *_zAxisymCoord3DMovePoint(const _zAxisymCoord3D *coord, const zVec3D *point, double dr, double dd, zVec3D *moved)
{
  zVec3D s;

  zVec3DCat( point, dd, &coord->axis, moved );
  if( dr == 0 ) return moved;
  if( coord->r > zTOL * ( coord->l + fabs( coord->d ) ) )
    return zVec3DCatDRC( moved, dr / coord->r, &coord->radvec );
  zVec3DOrthonormal( &coord->axis, &s );
  return zVec3DCatDRC( moved, dr, &s );
}

/* closest point to a 3D shape. */
double zShape3DClosest(const zShape3D *shape, const zVec3D *point, zVec3D *closestpoint)
{
  if( _zShape3DIsEmpty( shape ) ) return HUGE_VAL;
  return shape->com->_closest( shape->body, point, closestpoint );
}

/* signed closest point to a 3D shape. */
double zShape3DSignedClosest(const zShape3D *shape, const zVec3D *point, zVec3D *closestpoint)
{
  if( _zShape3DIsEmpty( shape ) ) return HUGE_VAL;
  return shape->com->_signedclosest( shape->body, point, closestpoint );
}

/* distance from a point to a 3D shape. */
double zShape3DDistFromPoint(const zShape3D *shape, const zVec3D *point)
{
  if( _zShape3DIsEmpty( shape ) ) return HUGE_VAL;
  return shape->com->_distfrompoint( shape->body, point );
}

/* signed distance from a point to a 3D shape. */
double zShape3DSignedDistFromPoint(const zShape3D *shape, const zVec3D *point)
{
  if( _zShape3DIsEmpty( shape ) ) return HUGE_VAL;
  return shape->com->_signeddistfrompoint( shape->body, point );
}

/* check if a point is inside of a 3D shape. */
bool zShape3DPointIsInside(const zShape3D *shape, const zVec3D *point, double margin)
{
  if( _zShape3DIsEmpty( shape ) ) return false;
  return shape->com->_pointisinside( shape->body, point, margin );
}

/* volume of a 3D shape. */
double zShape3DVolume(const zShape3D *shape)
{
  if( _zShape3DIsEmpty( shape ) ) return 0;
  return shape->com->_volume( shape->body );
}

/* barycenter of a 3D shape. */
zVec3D *zShape3DBarycenter(const zShape3D *shape, zVec3D *center)
{
  if( _zShape3DIsEmpty( shape ) ) return NULL;
  return shape->com->_barycenter( shape->body, center );
}

/* inertia tensor about barycenter of a 3D shape from mass. */
zMat3D *zShape3DBaryInertiaMass(const zShape3D *shape, double mass, zMat3D *inertia)
{
  if( _zShape3DIsEmpty( shape ) ) return NULL;
  return shape->com->_baryinertia_m( shape->body, mass, inertia );
}

/* inertia tensor about barycenter of a 3D shape. */
zMat3D *zShape3DBaryInertia(const zShape3D *shape, double density, zMat3D *inertia)
{
  if( _zShape3DIsEmpty( shape ) ) return NULL;
  return shape->com->_baryinertia_d( shape->body, density, inertia );
}

/* inertia tensor about origin of a 3D shape from mass. */
zMat3D *zShape3DInertiaMass(const zShape3D *shape, double mass, zMat3D *inertia)
{
  zVec3D c;

  if( !zShape3DBarycenter( shape, &c ) ) return NULL;
  if( !zShape3DBaryInertiaMass( shape, mass, inertia ) ) return NULL;
  return zMat3DCatVec3DDoubleOuterProdDRC( inertia, -mass, &c );
}

/* inertia tensor about origin of a 3D shape. */
zMat3D *zShape3DInertia(const zShape3D *shape, double density, zMat3D *inertia)
{
  zVec3D c;
  double mass;

  if( !zShape3DBarycenter( shape, &c ) ) return NULL;
  mass = density * zShape3DVolume( shape );
  if( !zShape3DBaryInertiaMass( shape, mass, inertia ) ) return NULL;
  return zMat3DCatVec3DDoubleOuterProdDRC( inertia, -mass, &c );
}

/* convert a shape to a polyhedron. */
zShape3D *zShape3DToPH(zShape3D *shape)
{
  zPH3D *ph;

  if( _zShape3DIsEmpty( shape ) ){
    ZRUNERROR( ZEO_ERR_SHAPE_EMPTY );
    return NULL;
  }
  if( shape->com == &zeo_shape3d_ph_com ) return shape;
  if( !( ph = zAlloc( zPH3D, 1 ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  if( shape->com->_toPH( shape->body, ph ) ){
    shape->com->_destroy( shape->body );
    free( shape->body );
    shape->body = ph;
    shape->com = &zeo_shape3d_ph_com;
    return shape;
  }
  zPH3DDestroy( ph );
  zFree( ph );
  return NULL;
}

/* put a sphere itself into a list instead of filling it. */
static int _zShape3DFillSphereSelf(const zSphere3D *sphere, double fillratio, zSphere3DList *list)
{
  if( !( fillratio > 0 && fillratio <= 1 ) ){
    ZRUNERROR( ZEO_ERR_PH_INVALID_FILLRATIO, fillratio );
    return 0;
  }
  if( !( zSphere3DRadius(sphere) > 0 ) ){
    ZRUNERROR( ZEO_ERR_PH_NOVOLUME );
    return 0;
  }
  zSphere3DListAdd( list, sphere );
  return zListSize(list);
}

/* fill a 3D shape with spheres. */
int zShape3DFillSphere(const zShape3D *shape, double fillratio, double tol, zSphere3DList *list)
{
  zPH3D ph;

  zListInit( list );
  if( _zShape3DIsEmpty( shape ) ){
    ZRUNERROR( ZEO_ERR_SHAPE_EMPTY );
    return 0;
  }
  if( shape->com == &zeo_shape3d_ph_com )
    return zPH3DFillSphere( (const zPH3D*)shape->body, fillratio, tol, list );
  if( shape->com == &zeo_shape3d_sphere_com )
    return _zShape3DFillSphereSelf( (const zSphere3D*)shape->body, fillratio, list );
  zPH3DInit( &ph );
  if( shape->com->_toPH( shape->body, &ph ) )
    zPH3DFillSphere( &ph, fillratio, tol, list );
  zPH3DDestroy( &ph );
  return zListSize(list);
}

/* convert a shape to a NURBS surface. */
zShape3D *zShape3DToNURBS(zShape3D *shape)
{
  zNURBS3D *nurbs;

  if( _zShape3DIsEmpty( shape ) ){
    ZRUNERROR( ZEO_ERR_SHAPE_EMPTY );
    return NULL;
  }
  if( shape->com == &zeo_shape3d_nurbs_com ) return shape;
  if( !( nurbs = zAlloc( zNURBS3D, 1 ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  if( !shape->com->_toNURBS( shape->body, nurbs ) ){
    zFree( nurbs );
    return NULL;
  }
  shape->com->_destroy( shape->body );
  free( shape->body );
  shape->body = nurbs;
  shape->com = &zeo_shape3d_nurbs_com;
  return shape;
}

/* assign methods for polyhedron class to a shape. */
static void _zShape3DAssignPH(zShape3D *shape)
{
  if( shape->com && shape->com != &zeo_shape3d_ph_com )
    ZRUNWARN( ZEO_WARN_SHAPE_OVRRDN_PH );
  zShape3DQueryAssign( shape, "polyhedron" );
}

/* put a 3D shape in a 3D octree. */
zVec3DOctree *zShape3DPutInOctree(const zShape3D *shape, zVec3DOctree *octree)
{
  int nd, nw, nh;
  int i, j, k;
  double d;
  zVec3D test_point;

  d = octree->resolution * 0.5;
  nd = zAABox3DDepth(&octree->root.region) / d;
  nw = zAABox3DWidth(&octree->root.region) / d;
  nh = zAABox3DHeight(&octree->root.region) / d;
  for( k=0; k<=nh; k++ ){
    for( j=0; j<=nw; j++ ){
      for( i=0; i<=nd; i++ ){
        zVec3DCreate( &test_point,
          zAABox3DXMin(&octree->root.region) + i * d,
          zAABox3DYMin(&octree->root.region) + j * d,
          zAABox3DZMin(&octree->root.region) + k * d );
        if( zShape3DPointIsInside( shape, &test_point, 0 ) )
          zVec3DOctreeAddPoint( octree, &test_point );
      }
    }
  }
  zVec3DOctreeUnifyOctant( octree );
  return octree;
}

/* read a shape from a STL file. */
zShape3D *zShape3DReadFileSTL(zShape3D *shape, const char *filename)
{
  char buf[BUFSIZ];

  _zShape3DAssignPH( shape );
  if( !zPH3DReadFileSTL( zShape3DPH(shape), filename, buf, BUFSIZ ) ) return NULL;
  if( !zNamePtr(shape) )
    if( !zNameSet( shape, buf ) ) return NULL;
  return shape;
}

/* read a shape from a PLY file. */
zShape3D *zShape3DReadFilePLY(zShape3D *shape, const char *filename)
{
  _zShape3DAssignPH( shape );
  if( !zPH3DReadFilePLY( zShape3DPH(shape), filename ) ) return NULL;
  return shape;
}

/* read a shape from a OBJ file. */
zShape3D *zShape3DReadFileOBJ(zShape3D *shape, const char *filename)
{
  _zShape3DAssignPH( shape );
  if( !zPH3DReadFileOBJ( zShape3DPH(shape), filename ) ) return NULL;
  return shape;
}

#ifdef __ZEO_USE_DAE
/* read a shape from a DAE file. */
zShape3D *zShape3DReadFileDAE(zShape3D *shape, const char *filename)
{
  _zShape3DAssignPH( shape );
  if( !zPH3DReadFileDAE( zShape3DPH(shape), filename ) ) return NULL;
  return shape;
}
#endif /* __ZEO_USE_DAE */

/* read a 3D shape from a file in an external format. */
static zShape3D *_zShape3DReadFileEXT(zShape3D *shape, const char filename[])
{
  char *suffix, suffix_lower[BUFSIZ];

  if( !( suffix = zGetSuffix( filename ) ) ) return NULL;
  zStrToLower( suffix, BUFSIZ, suffix_lower );
  if( strcmp( suffix_lower, "ztk" ) == 0 ){
    return zShape3DReadZTK( shape, filename );
  } else
  if( strcmp( suffix_lower, "stl" ) == 0 ){
    return zShape3DReadFileSTL( shape, filename );
  } else
  if( strcmp( suffix_lower, "obj" ) == 0 ){
    return zShape3DReadFileOBJ( shape, filename );
  } else
  if( strcmp( suffix_lower, "ply" ) == 0 ){
    return zShape3DReadFilePLY( shape, filename );
  } else
  if( strcmp( suffix_lower, "dae" ) == 0 ){
#ifdef __ZEO_USE_DAE
    return zShape3DReadFileDAE( shape, filename );
#else
    ZRUNWARN( ZEO_ERR_DAE_UNSUPPORTED );
#endif
  } else{
    ZRUNERROR( ZEO_WARN_SHAPE_UNKNOWNFORMAT, suffix );
  }
  return NULL;
}

/* parse ZTK format */

/* read the number of division for smooth primitives from a ZTK format processor. */
int zShape3DDivFromZTK(ZTK *ztk)
{
  int val;
  return ( val = ZTKInt(ztk) ) > 0 ? val : ZEO_SHAPE_DEFAULT_DIV;
}

typedef struct{
  zShape3DArray *sarray;
  zOpticalInfoArray *oarray;
  zTextureArray *tarray;
  bool imported;
  zFrame3D f;
  bool xformed;
} _zShape3DRefPrp;

static void *_zShape3DNameFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  zShape3D *shape = NULL;
  if( ((_zShape3DRefPrp*)arg)->sarray )
    zArrayFindName( ((_zShape3DRefPrp*)arg)->sarray, ZTKVal(ztk), shape );
  if( shape ){
    ZRUNWARN( ZEO_WARN_SHAPE_DUP, ZTKVal(ztk) );
    return NULL;
  }
  zNameSet( (zShape3D*)obj, ZTKVal(ztk) );
  return zNamePtr((zShape3D*)obj) ? obj : NULL;
}
static void *_zShape3DTypeFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  return zShape3DQueryAssign( (zShape3D*)obj, ZTKVal(ztk) );
}
static void *_zShape3DOpticFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  if( ((_zShape3DRefPrp*)arg)->oarray )
    zArrayFindName( ((_zShape3DRefPrp*)arg)->oarray, ZTKVal(ztk), zShape3DOptic((zShape3D*)obj) );
  if( !zShape3DOptic((zShape3D*)obj) )
    ZRUNWARN( ZEO_WARN_SHAPE_UNKNOWNOPTIC, ZTKVal(ztk) );
  return obj;
}
static void *_zShape3DTextureFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  if( ((_zShape3DRefPrp*)arg)->tarray )
    zArrayFindName( ((_zShape3DRefPrp*)arg)->tarray, ZTKVal(ztk), zShape3DTexture((zShape3D*)obj) );
  if( !zShape3DTexture((zShape3D*)obj) )
    ZRUNWARN( ZEO_WARN_SHAPE_UNKNOWNTEXTURE, ZTKVal(ztk) );
  return obj;
}
static void *_zShape3DMirrorFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  zShape3D *ref = NULL;
  if( ((_zShape3DRefPrp*)arg)->sarray )
    zArrayFindName( ((_zShape3DRefPrp*)arg)->sarray, ZTKVal(ztk), ref );
  if( ref ){
    if( !ZTKValNext(ztk) ) return NULL;
    if( !zShape3DMirror( ref, (zShape3D*)obj, zAxisFromStr(ZTKVal(ztk)) ) ) return NULL;
    ((_zShape3DRefPrp*)arg)->imported = true;
  } else
    ZRUNWARN( ZEO_ERR_SHAPE_UNDEF, ZTKVal(ztk) );
  return obj;
}
static void *_zShape3DImportFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  if( ( obj = _zShape3DReadFileEXT( (zShape3D*)obj, ZTKVal(ztk) ) ) ){
    ((_zShape3DRefPrp*)arg)->imported = true;
    if( ZTKValNext(ztk) )
      zPH3DScaleDRC( zShape3DPH((zShape3D*)obj), atof(ZTKVal(ztk)) );
  }
  return obj;
}

static void *_zShape3DPosFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  ((_zShape3DRefPrp*)arg)->xformed = true;
  zVec3DFromZTK( zFrame3DPos(&((_zShape3DRefPrp*)arg)->f), ztk );
  return obj;
}
static void *_zShape3DAttFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  ((_zShape3DRefPrp*)arg)->xformed = true;
  zMat3DFromZTK( zFrame3DAtt(&((_zShape3DRefPrp*)arg)->f), ztk );
  return obj;
}
static void *_zShape3DRotFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  zVec3D aa;
  ((_zShape3DRefPrp*)arg)->xformed = true;
  zAAFromZTK( &aa, ztk );
  zMat3DRotDRC( zFrame3DAtt(&((_zShape3DRefPrp*)arg)->f), &aa );
  return obj;
}
static void *_zShape3DFrameFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  ((_zShape3DRefPrp*)arg)->xformed = true;
  zFrame3DFromZTK( &((_zShape3DRefPrp*)arg)->f, ztk );
  return obj;
}

static bool _zShape3DNameFPrint(FILE *fp, int i, const void *obj){
  fprintf( fp, "%s\n", zName((zShape3D*)obj) );
  return true;
}
static bool _zShape3DTypeFPrint(FILE *fp, int i, const void *obj){
  fprintf( fp, "%s\n", ((zShape3D*)obj)->com->typestr );
  return true;
}
static bool _zShape3DOpticFPrint(FILE *fp, int i, const void *obj){
  if( !zShape3DOptic((zShape3D*)obj) ) return false;
  fprintf( fp, "%s\n", zName(zShape3DOptic((zShape3D*)obj)) );
  return true;
}
static bool _zShape3DTextureFPrint(FILE *fp, int i, const void *obj){
  if( !zShape3DTexture((zShape3D*)obj) ) return false;
  fprintf( fp, "%s\n", zName(zShape3DTexture((zShape3D*)obj)) );
  return true;
}

static const ZTKPrp __ztk_prp_shape[] = {
  { ZTK_KEY_ZEO_SHAPE3D_NAME,    1, _zShape3DNameFromZTK, _zShape3DNameFPrint },
  { ZTK_KEY_ZEO_SHAPE3D_TYPE,    1, _zShape3DTypeFromZTK, _zShape3DTypeFPrint },
  { ZTK_KEY_ZEO_SHAPE3D_OPTIC,   1, _zShape3DOpticFromZTK, _zShape3DOpticFPrint },
  { ZTK_KEY_ZEO_SHAPE3D_TEXTURE, 1, _zShape3DTextureFromZTK, _zShape3DTextureFPrint },
  { ZTK_KEY_ZEO_SHAPE3D_MIRROR,  1, _zShape3DMirrorFromZTK, NULL },
  { ZTK_KEY_ZEO_SHAPE3D_IMPORT,  1, _zShape3DImportFromZTK, NULL },
  { ZTK_KEY_ZEO_SHAPE3D_POS,     1, _zShape3DPosFromZTK, NULL },
  { ZTK_KEY_ZEO_SHAPE3D_ATT,     1, _zShape3DAttFromZTK, NULL },
  { ZTK_KEY_ZEO_SHAPE3D_ROT,    -1, _zShape3DRotFromZTK, NULL },
  { ZTK_KEY_ZEO_SHAPE3D_FRAME,   1, _zShape3DFrameFromZTK, NULL },
};

/* read a 3D shape from a ZTK format processor. */
zShape3D *zShape3DFromZTK(zShape3D *shape, zShape3DArray *sarray, zOpticalInfoArray *oarray, zTextureArray *tarray, ZTK *ztk)
{
  _zShape3DRefPrp prp;

  zShape3DInit( shape );
  /* type, name, associated optical info, and mirroring/importing operations */
  prp.sarray = sarray;
  prp.oarray = oarray;
  prp.tarray = tarray;
  prp.imported = false;
  zFrame3DIdent( &prp.f );
  prp.xformed = false;
  if( !_ZTKEvalKey( shape, &prp, ztk, __ztk_prp_shape ) ) return NULL;
  if( !prp.imported ){
    if( !shape->com ){
      ZRUNERROR( ZEO_ERR_SHAPE_INVALID_TYPE );
      return NULL;
    }
    if( !shape->com->_fromZTK( shape->body, ztk ) ) return NULL;
  }
  if( prp.xformed ){
    shape->com->_xform( shape->body, &prp.f, shape->body );
  }
  return shape;
}

/* print out a 3D shape to a file. */
void zShape3DFPrintZTK(FILE *fp, const zShape3D *shape)
{
  if( _zShape3DIsEmpty( shape ) ) return;
  _ZTKPrpKeyFPrint( fp, (void *)shape, __ztk_prp_shape );
  shape->com->_fprintZTK( fp, shape->body );
  fprintf( fp, "\n" );
}

/* read a 3D shape from a ZTK format file. */
zShape3D *zShape3DReadZTK(zShape3D *shape, const char filename[])
{
  ZTK ztk;

  ZTKInit( &ztk );
  ZTKParse( &ztk, filename );
  shape = zShape3DFromZTK( shape, NULL, NULL, NULL, &ztk );
  ZTKDestroy( &ztk );
  return shape;
}

/* write a 3D shape to a ZTK format file. */
bool zShape3DWriteZTK(const zShape3D *shape, const char filename[])
{
  FILE *fp;

  if( !( fp = zOpenZTKFile( filename, "w" ) ) ){
    ZOPENERROR( filename );
    return false;
  }
  zShape3DFPrintZTK( fp, shape );
  fclose( fp );
  return true;
}

/* read a 3D shape from a file. */
zShape3D *zShape3DReadFile(zShape3D *shape, const char filename[])
{
  char *suffix;

  zShape3DInit( shape );
  suffix = zGetSuffix( filename );
  if( strcmp( suffix, ZEDA_ZTK_SUFFIX ) == 0 ){
    shape = zShape3DReadZTK( shape, filename );
  } else{
    shape = _zShape3DReadFileEXT( shape, filename );
  }
  return shape;
}

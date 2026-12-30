/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_multishape3d - multiple 3D shapes.
 */

#include <zeo/zeo_multishape3d.h>
#include <zeo/zeo_bv3d.h>

/* maximum number of characters added to the base name of shapes for identifiers of them. */
#define _ZEO_MULTISHAPE_NAME_DIGIT 16

/* initialize multiple shapes. */
zMultiShape3D *zMultiShape3DInit(zMultiShape3D *ms)
{
  zArrayInit( zMultiShape3DShapeArray(ms) );
  zArrayInit( zMultiShape3DOpticArray(ms) );
  zArrayInit( zMultiShape3DTextureArray(ms) );
  return ms;
}

/* destroy multiple shapes. */
void zMultiShape3DDestroy(zMultiShape3D *ms)
{
  int i;

  if( !ms ) return;
  for( i=0; i<zMultiShape3DShapeNum(ms); i++ )
    zShape3DDestroy( zMultiShape3DShape(ms,i) );
  zArrayFree( zMultiShape3DShapeArray(ms) );
  for( i=0; i<zMultiShape3DOpticNum(ms); i++ )
    zOpticalInfoDestroy( zMultiShape3DOptic(ms,i) );
  zArrayFree( zMultiShape3DOpticArray(ms) );
  for( i=0; i<zMultiShape3DTextureNum(ms); i++ )
    zTextureDestroy( zMultiShape3DTexture(ms,i) );
  zArrayFree( zMultiShape3DTextureArray(ms) );
}

/* find the counterpart in an array of a set of optical information referred to by a shape, where the array has
 * copies of the elements of the original one in the same order. That out of the original array is returned as
 * it is. */
static zOpticalInfo *_zMultiShape3DFindClonedOptic(const zOpticalInfoArray *org, const zOpticalInfoArray *cln, zOpticalInfo *optic)
{
  int i;

  for( i=0; i<zArraySize(org); i++ )
    if( optic == zArrayElemNC(org,i) ) return zArrayElemNC(cln,i);
  return optic;
}

/* find the counterpart in an array of a texture referred to by a shape in the same way. */
static zTexture *_zMultiShape3DFindClonedTexture(const zTextureArray *org, const zTextureArray *cln, zTexture *texture)
{
  int i;

  for( i=0; i<zArraySize(org); i++ )
    if( texture == zArrayElemNC(org,i) ) return zArrayElemNC(cln,i);
  return texture;
}

/* clone multiple shapes. */
zMultiShape3D *zMultiShape3DClone(const zMultiShape3D *org)
{
  zMultiShape3D *cln;
  int i;

  if( !( cln = zAlloc( zMultiShape3D, 1 ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  zMultiShape3DInit( cln );
  /* optical info. array */
  zMultiShape3DAllocOpticArray( cln, zMultiShape3DOpticNum(org) );
  if( zMultiShape3DOpticNum(cln) != zMultiShape3DOpticNum(org) ) goto FAILURE;
  for( i=0; i<zMultiShape3DOpticNum(cln); i++ )
    if( !zOpticalInfoClone( zMultiShape3DOptic(org,i), zMultiShape3DOptic(cln,i) ) ) goto FAILURE;
  /* texture array */
  zMultiShape3DAllocTextureArray( cln, zMultiShape3DTextureNum(org) );
  if( zMultiShape3DTextureNum(cln) != zMultiShape3DTextureNum(org) ) goto FAILURE;
  for( i=0; i<zMultiShape3DTextureNum(cln); i++ )
    if( !zTextureClone( zMultiShape3DTexture(org,i), zMultiShape3DTexture(cln,i) ) ) goto FAILURE;
  /* shape array */
  zMultiShape3DAllocShapeArray( cln, zMultiShape3DShapeNum(org) );
  if( zMultiShape3DShapeNum(cln) != zMultiShape3DShapeNum(org) ) goto FAILURE;
  for( i=0; i<zMultiShape3DShapeNum(cln); i++ ){
    if( !zShape3DClone( zMultiShape3DShape(org,i), zMultiShape3DShape(cln,i),
          _zMultiShape3DFindClonedOptic( zMultiShape3DOpticArray(org), zMultiShape3DOpticArray(cln), zShape3DOptic(zMultiShape3DShape(org,i)) ) ) ) goto FAILURE;
    zShape3DSetTexture( zMultiShape3DShape(cln,i),
      _zMultiShape3DFindClonedTexture( zMultiShape3DTextureArray(org), zMultiShape3DTextureArray(cln), zShape3DTexture(zMultiShape3DShape(org,i)) ) );
  }
  return cln;

 FAILURE:
  zMultiShape3DDestroy( cln );
  free( cln );
  return NULL;
}

/* find a set of optical information of multiple shapes by a name. */
zOpticalInfo *zMultiShape3DFindOptic(const zMultiShape3D *ms, const char *name)
{
  zOpticalInfo *optic;

  zArrayFindName( zMultiShape3DOpticArray(ms), name, optic );
  return optic;
}

/* find a texture of multiple shapes by a name. */
zTexture *zMultiShape3DFindTexture(const zMultiShape3D *ms, const char *name)
{
  zTexture *texture;

  zArrayFindName( zMultiShape3DTextureArray(ms), name, texture );
  return texture;
}

/* find a shape of multiple shapes by a name. */
zShape3D *zMultiShape3DFindShape(const zMultiShape3D *ms, const char *name)
{
  zShape3D *shape;

  zArrayFindName( zMultiShape3DShapeArray(ms), name, shape );
  return shape;
}

/* expand the array of sets of optical information of multiple shapes by a number. The new ones are
 * initialized. The shapes are updated to refer to the moved ones if the array is reallocated. */
static bool _zMultiShape3DExpandOpticArray(zMultiShape3D *ms, int num)
{
  zOpticalInfoArray array;
  zShape3D *shape;
  int i, size;

  size = zMultiShape3DOpticNum(ms);
  if( size + num <= zArrayCapacity(zMultiShape3DOpticArray(ms)) ){
    zMultiShape3DSetOpticNum( ms, size + num );
  } else{
    if( zArrayIsBorrowed(zMultiShape3DOpticArray(ms)) ){
      ZRUNERROR( ZEDA_ERR_ARRAY_BORROWED );
      return false;
    }
    zArrayInit( &array );
    zArrayExpand( &array, zOpticalInfo, size + num );
    if( zArraySize(&array) != size + num ) return false;
    if( size > 0 )
      memcpy( (void *)zArrayBuf(&array), (void *)zMultiShape3DOpticBuf(ms), sizeof(zOpticalInfo)*size );
    for( i=0; i<zMultiShape3DShapeNum(ms); i++ ){
      shape = zMultiShape3DShape(ms,i);
      zShape3DSetOptic( shape, _zMultiShape3DFindClonedOptic( zMultiShape3DOpticArray(ms), &array, zShape3DOptic(shape) ) );
    }
    zArrayMoveTo( &array, zMultiShape3DOpticArray(ms) );
  }
  for( i=size; i<zMultiShape3DOpticNum(ms); i++ )
    zOpticalInfoInit( zMultiShape3DOptic(ms,i) );
  return true;
}

/* expand the array of textures of multiple shapes by a number in the same way. */
static bool _zMultiShape3DExpandTextureArray(zMultiShape3D *ms, int num)
{
  zTextureArray array;
  zShape3D *shape;
  int i, size;

  size = zMultiShape3DTextureNum(ms);
  if( size + num <= zArrayCapacity(zMultiShape3DTextureArray(ms)) ){
    zMultiShape3DSetTextureNum( ms, size + num );
  } else{
    if( zArrayIsBorrowed(zMultiShape3DTextureArray(ms)) ){
      ZRUNERROR( ZEDA_ERR_ARRAY_BORROWED );
      return false;
    }
    zArrayInit( &array );
    zArrayExpand( &array, zTexture, size + num );
    if( zArraySize(&array) != size + num ) return false;
    if( size > 0 )
      memcpy( (void *)zArrayBuf(&array), (void *)zMultiShape3DTextureBuf(ms), sizeof(zTexture)*size );
    for( i=0; i<zMultiShape3DShapeNum(ms); i++ ){
      shape = zMultiShape3DShape(ms,i);
      zShape3DSetTexture( shape, _zMultiShape3DFindClonedTexture( zMultiShape3DTextureArray(ms), &array, zShape3DTexture(shape) ) );
    }
    zArrayMoveTo( &array, zMultiShape3DTextureArray(ms) );
  }
  for( i=size; i<zMultiShape3DTextureNum(ms); i++ )
    zTextureInit( zMultiShape3DTexture(ms,i) );
  return true;
}

/* expand the array of shapes of multiple shapes by a number. The new ones are initialized. */
static bool _zMultiShape3DExpandShapeArray(zMultiShape3D *ms, int num)
{
  int i, size;

  size = zMultiShape3DShapeNum(ms);
  zArrayExpand( zMultiShape3DShapeArray(ms), zShape3D, size + num );
  if( zMultiShape3DShapeNum(ms) != size + num ) return false;
  for( i=size; i<zMultiShape3DShapeNum(ms); i++ )
    zShape3DInit( zMultiShape3DShape(ms,i) );
  return true;
}

/* remove shapes, sets of optical information and textures added to multiple shapes, so that the numbers of
 * them are restored. */
static void _zMultiShape3DRestore(zMultiShape3D *ms, int num_shape, int num_optic, int num_texture)
{
  int i;

  for( i=num_shape; i<zMultiShape3DShapeNum(ms); i++ )
    zShape3DDestroy( zMultiShape3DShape(ms,i) );
  zMultiShape3DSetShapeNum( ms, num_shape );
  for( i=num_optic; i<zMultiShape3DOpticNum(ms); i++ )
    zOpticalInfoDestroy( zMultiShape3DOptic(ms,i) );
  zMultiShape3DSetOpticNum( ms, num_optic );
  for( i=num_texture; i<zMultiShape3DTextureNum(ms); i++ )
    zTextureDestroy( zMultiShape3DTexture(ms,i) );
  zMultiShape3DSetTextureNum( ms, num_texture );
}

/* check if an instance of a named class is named. */
#define _zNameIsValid(c) ( zNamePtr(c) && strcmp( zNamePtr(c), ZNONAME ) != 0 )

/* check if two sets of optical information have the same parameters. */
static bool _zMultiShape3DOpticIsSame(const zOpticalInfo *oi1, const zOpticalInfo *oi2)
{
#define _zRGBIsSame(c1,c2) ( (c1)->r == (c2)->r && (c1)->g == (c2)->g && (c1)->b == (c2)->b )
  return _zRGBIsSame( &oi1->ambient, &oi2->ambient ) &&
         _zRGBIsSame( &oi1->diffuse, &oi2->diffuse ) &&
         _zRGBIsSame( &oi1->specular, &oi2->specular ) &&
         _zRGBIsSame( &oi1->reflectivity, &oi2->reflectivity ) &&
         oi1->roughness == oi2->roughness && oi1->opacity == oi2->opacity &&
         oi1->transmission == oi2->transmission && oi1->ior == oi2->ior;
#undef _zRGBIsSame
}

/* add a set of optical information to multiple shapes. */
zOpticalInfo *zMultiShape3DAddOptic(zMultiShape3D *ms, const zOpticalInfo *oi)
{
  zOpticalInfo *optic;
  int i;

  for( i=0; i<zMultiShape3DOpticNum(ms); i++ )
    if( oi == ( optic = zMultiShape3DOptic(ms,i) ) ) return optic;
  if( !_zNameIsValid(oi) ){
    ZRUNERROR( ZEO_ERR_MULTISHAPE_UNNAMED_OPTIC );
    return NULL;
  }
  if( ( optic = zMultiShape3DFindOptic( ms, zName(oi) ) ) ){
    if( _zMultiShape3DOpticIsSame( oi, optic ) ) return optic;
    ZRUNERROR( ZEO_ERR_MULTISHAPE_DUP_OPTIC, zName(oi) );
    return NULL;
  }
  if( !_zMultiShape3DExpandOpticArray( ms, 1 ) ) return NULL;
  optic = zArrayHead(zMultiShape3DOpticArray(ms));
  if( !zOpticalInfoClone( oi, optic ) ){
    zMultiShape3DSetOpticNum( ms, zMultiShape3DOpticNum(ms)-1 );
    return NULL;
  }
  return optic;
}

/* associate a shape with a set of optical information of multiple shapes. */
bool zMultiShape3DSetShapeOptic(zMultiShape3D *ms, const char *shapename, const char *oiname)
{
  zShape3D *shape;
  zOpticalInfo *optic;

  if( !( shape = zMultiShape3DFindShape( ms, shapename ) ) ){
    ZRUNWARN( ZEO_ERR_SHAPE_UNDEF, shapename ? shapename : ZNONAME );
    return false;
  }
  if( !( optic = zMultiShape3DFindOptic( ms, oiname ) ) ){
    ZRUNWARN( ZEO_WARN_SHAPE_UNKNOWNOPTIC, oiname ? oiname : ZNONAME );
    return false;
  }
  zShape3DSetOptic( shape, optic );
  return true;
}

/* add a texture to multiple shapes. If it is already in the multiple shapes, nothing is added. */
static zTexture *_zMultiShape3DAddTexture(zMultiShape3D *ms, const zTexture *src)
{
  zTexture *texture;
  int i;

  for( i=0; i<zMultiShape3DTextureNum(ms); i++ )
    if( src == ( texture = zMultiShape3DTexture(ms,i) ) ) return texture;
  if( !_zNameIsValid(src) ){
    ZRUNERROR( ZEO_ERR_MULTISHAPE_UNNAMED_TEXTURE );
    return NULL;
  }
  if( zMultiShape3DFindTexture( ms, zName(src) ) ){
    ZRUNERROR( ZEO_ERR_MULTISHAPE_DUP_TEXTURE, zName(src) );
    return NULL;
  }
  if( !_zMultiShape3DExpandTextureArray( ms, 1 ) ) return NULL;
  texture = zArrayHead(zMultiShape3DTextureArray(ms));
  if( !zTextureClone( src, texture ) ){
    zMultiShape3DSetTextureNum( ms, zMultiShape3DTextureNum(ms)-1 );
    return NULL;
  }
  return texture;
}

/* add a shape to multiple shapes. */
zShape3D *zMultiShape3DAddShape(zMultiShape3D *ms, const zShape3D *shape)
{
  zShape3D *cln;
  zOpticalInfo *optic = NULL;
  zTexture *texture = NULL;
  int num_shape, num_optic, num_texture;

  if( !_zNameIsValid(shape) ){
    ZRUNERROR( ZEO_ERR_MULTISHAPE_UNNAMED_SHAPE );
    return NULL;
  }
  if( zMultiShape3DFindShape( ms, zName(shape) ) ){
    ZRUNERROR( ZEO_ERR_MULTISHAPE_DUP_SHAPE, zName(shape) );
    return NULL;
  }
  num_shape = zMultiShape3DShapeNum(ms);
  num_optic = zMultiShape3DOpticNum(ms);
  num_texture = zMultiShape3DTextureNum(ms);
  if( zShape3DOptic(shape) && !( optic = zMultiShape3DAddOptic( ms, zShape3DOptic(shape) ) ) ) goto FAILURE;
  if( zShape3DTexture(shape) && !( texture = _zMultiShape3DAddTexture( ms, zShape3DTexture(shape) ) ) ) goto FAILURE;
  if( !_zMultiShape3DExpandShapeArray( ms, 1 ) ) goto FAILURE;
  cln = zArrayHead(zMultiShape3DShapeArray(ms));
  if( !zShape3DClone( shape, cln, optic ) ) goto FAILURE;
  zShape3DSetTexture( cln, texture );
  return cln;

 FAILURE:
  _zMultiShape3DRestore( ms, num_shape, num_optic, num_texture );
  return NULL;
}

/* check if multiple shapes can be merged to another without any conflicts of names. */
static bool _zMultiShape3DIsMergeable(const zMultiShape3D *ms, const zMultiShape3D *subms)
{
  zOpticalInfo *optic;
  int i;

  for( i=0; i<zMultiShape3DShapeNum(subms); i++ )
    if( zMultiShape3DFindShape( ms, zName(zMultiShape3DShape(subms,i)) ) ){
      ZRUNERROR( ZEO_ERR_MULTISHAPE_DUP_SHAPE, zName(zMultiShape3DShape(subms,i)) );
      return false;
    }
  for( i=0; i<zMultiShape3DOpticNum(subms); i++ )
    if( ( optic = zMultiShape3DFindOptic( ms, zName(zMultiShape3DOptic(subms,i)) ) ) &&
        !_zMultiShape3DOpticIsSame( optic, zMultiShape3DOptic(subms,i) ) ){
      ZRUNERROR( ZEO_ERR_MULTISHAPE_DUP_OPTIC, zName(optic) );
      return false;
    }
  for( i=0; i<zMultiShape3DTextureNum(subms); i++ )
    if( zMultiShape3DFindTexture( ms, zName(zMultiShape3DTexture(subms,i)) ) ){
      ZRUNERROR( ZEO_ERR_MULTISHAPE_DUP_TEXTURE, zName(zMultiShape3DTexture(subms,i)) );
      return false;
    }
  return true;
}

/* merge multiple shapes to another. */
zMultiShape3D *zMultiShape3DMerge(zMultiShape3D *ms, const zMultiShape3D *subms)
{
  zShape3D *shape;
  zOpticalInfo *optic;
  int num_shape, num_optic, num_texture, i, j, n;

  if( ms == subms ){
    ZRUNERROR( ZEO_ERR_MULTISHAPE_SELFMERGE );
    return NULL;
  }
  if( !_zMultiShape3DIsMergeable( ms, subms ) ) return NULL;
  num_shape = zMultiShape3DShapeNum(ms);
  num_optic = zMultiShape3DOpticNum(ms);
  num_texture = zMultiShape3DTextureNum(ms);
  /* the clones of shapes refer to the original optical information and textures at first, and are updated
   * whenever the arrays are reallocated */
  if( !_zMultiShape3DExpandShapeArray( ms, zMultiShape3DShapeNum(subms) ) ) goto FAILURE;
  for( i=0; i<zMultiShape3DShapeNum(subms); i++ ){
    shape = zMultiShape3DShape(subms,i);
    if( !zShape3DClone( shape, zMultiShape3DShape(ms,num_shape+i), zShape3DOptic(shape) ) ) goto FAILURE;
  }
  /* optical info. array, where those with the same names and parameters are shared */
  for( n=0, i=0; i<zMultiShape3DOpticNum(subms); i++ )
    if( !zMultiShape3DFindOptic( ms, zName(zMultiShape3DOptic(subms,i)) ) ) n++;
  if( !_zMultiShape3DExpandOpticArray( ms, n ) ) goto FAILURE;
  for( n=num_optic, i=0; i<zMultiShape3DOpticNum(subms); i++ ){
    zNameFind( zMultiShape3DOpticBuf(ms), num_optic, zName(zMultiShape3DOptic(subms,i)), optic );
    if( !optic ){
      optic = zMultiShape3DOptic(ms,n);
      n++;
      if( !zOpticalInfoClone( zMultiShape3DOptic(subms,i), optic ) ) goto FAILURE;
    }
    for( j=num_shape; j<zMultiShape3DShapeNum(ms); j++ )
      if( zShape3DOptic(zMultiShape3DShape(ms,j)) == zMultiShape3DOptic(subms,i) )
        zShape3DSetOptic( zMultiShape3DShape(ms,j), optic );
  }
  /* texture array */
  if( !_zMultiShape3DExpandTextureArray( ms, zMultiShape3DTextureNum(subms) ) ) goto FAILURE;
  for( i=0; i<zMultiShape3DTextureNum(subms); i++ ){
    if( !zTextureClone( zMultiShape3DTexture(subms,i), zMultiShape3DTexture(ms,num_texture+i) ) ) goto FAILURE;
    for( j=num_shape; j<zMultiShape3DShapeNum(ms); j++ )
      if( zShape3DTexture(zMultiShape3DShape(ms,j)) == zMultiShape3DTexture(subms,i) )
        zShape3DSetTexture( zMultiShape3DShape(ms,j), zMultiShape3DTexture(ms,num_texture+i) );
  }
  return ms;

 FAILURE:
  _zMultiShape3DRestore( ms, num_shape, num_optic, num_texture );
  return NULL;
}

/* add a list of polyhedra to multiple shapes. */
zMultiShape3D *zMultiShape3DAddPH3DList(zMultiShape3D *ms, const zPH3DList *list, const char *basename, const zOpticalInfo *oi)
{
  zPH3DListCell *cp;
  zShape3D *shape;
  zOpticalInfo *optic = NULL;
  char *name;
  int num_shape, num_optic, i;

  if( !basename ){
    ZRUNERROR( ZEO_ERR_MULTISHAPE_UNNAMED_SHAPE );
    return NULL;
  }
  if( !( name = zAlloc( char, strlen(basename)+_ZEO_MULTISHAPE_NAME_DIGIT ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  num_shape = zMultiShape3DShapeNum(ms);
  num_optic = zMultiShape3DOpticNum(ms);
  for( i=0; i<zListSize(list); i++ ){
    sprintf( name, "%s%d", basename, i );
    if( zMultiShape3DFindShape( ms, name ) ){
      ZRUNERROR( ZEO_ERR_MULTISHAPE_DUP_SHAPE, name );
      free( name );
      return NULL;
    }
  }
  if( oi && !( optic = zMultiShape3DAddOptic( ms, oi ) ) ) goto FAILURE;
  if( !_zMultiShape3DExpandShapeArray( ms, zListSize(list) ) ) goto FAILURE;
  i = 0;
  zListForEach( list, cp ){
    shape = zMultiShape3DShape(ms,num_shape+i);
    sprintf( name, "%s%d", basename, i );
    if( !zNameSet( shape, name ) ||
        !( shape->body = ( shape->com = &zeo_shape3d_ph_com )->_clone( &cp->data ) ) ) goto FAILURE;
    zShape3DSetOptic( shape, optic );
    i++;
  }
  free( name );
  return ms;

 FAILURE:
  free( name );
  _zMultiShape3DRestore( ms, num_shape, num_optic, zMultiShape3DTextureNum(ms) );
  return NULL;
}

/* convert a list of polyhedra to multiple shapes. */
zMultiShape3D *zMultiShape3DFromPH3DList(zMultiShape3D *ms, const zPH3DList *list, const char *basename, const zOpticalInfo *oi)
{
  zMultiShape3DInit( ms );
  if( zMultiShape3DAddPH3DList( ms, list, basename, oi ) ) return ms;
  zMultiShape3DDestroy( ms );
  return NULL;
}

/* find contiguous vertex of multiple shapes to a point. */
const zVec3D *zMultiShape3DContigVert(const zMultiShape3D *ms, const zVec3D *point, double *distance)
{
  int i;
  const zVec3D *v = NULL, *nv;
  double dist, dist_min = HUGE_VAL;

  for( i=0; i<zMultiShape3DShapeNum(ms); i++ ){
    nv = zShape3DContigVert( zMultiShape3DShape(ms,i), point, &dist );
    if( dist < dist_min ){
      v = nv;
      dist_min = dist;
    }
  }
  if( distance ) *distance = dist_min;
  return v;
}

/* find the closest point on multiple shapes from a point. */
double zMultiShape3DClosest(const zMultiShape3D *ms, const zVec3D *point, zVec3D *closestpoint)
{
  int i;
  zVec3D cp;
  double dist, dist_min = HUGE_VAL;

  for( i=0; i<zMultiShape3DShapeNum(ms); i++ )
    if( ( dist = zShape3DClosest( zMultiShape3DShape(ms,i), point, &cp ) ) < dist_min ){
      zVec3DCopy( &cp, closestpoint );
      dist_min = dist;
    }
  return dist_min;
}

/* check if a point is inside of multiple shapes. */
bool zMultiShape3DPointIsInside(const zMultiShape3D *ms, const zVec3D *point, double margin)
{
  int i;

  for( i=0; i<zMultiShape3DShapeNum(ms); i++ )
    if( zShape3DPointIsInside( zMultiShape3DShape(ms,i), point, margin ) )
      return true;
  return false;
}

/* convert multiple shapes to polyhedra. */
zMultiShape3D *zMultiShape3DToPH(zMultiShape3D *ms)
{
  int i;

  for( i=0; i<zMultiShape3DShapeNum(ms); i++ )
    if( !zShape3DToPH( zMultiShape3DShape(ms,i) ) ) return NULL;
  return ms;
}

/* export a set of vertices of multiple 3D shapes. */
zVec3DData *zMultiShape3DVertData(const zMultiShape3D *ms, zVec3DData *data)
{
  zShape3D *sp, s;
  int i, j;
  bool result = true;

  zVec3DDataInitList( data );
  for( i=0; i<zMultiShape3DShapeNum(ms); i++ ){
    sp = zMultiShape3DShape(ms,i);
    if( sp->com == &zeo_shape3d_ph_com ){
      for( j=0; j<zShape3DVertNum(sp); j++ ){
        if( !zVec3DDataAdd( data, zShape3DVert(sp,j) ) ) goto ZEO_MULTISHAPE3DVERTDATA_ERROR;
      }
    } else{
      zShape3DClone( sp, &s, NULL );
      if( !zShape3DToPH( &s ) ){
        result = false;
      } else
      for( j=0; j<zShape3DVertNum(&s); j++ ){
        if( !zVec3DDataAdd( data, zShape3DVert(&s,j) ) ) result = false;
      }
      zShape3DDestroy( &s );
      if( !result ) goto ZEO_MULTISHAPE3DVERTDATA_ERROR;
    }
  }
  return data;

 ZEO_MULTISHAPE3DVERTDATA_ERROR:
  zVec3DDataDestroy( data );
  return NULL;
}

/* generate the bounding ball of multiple 3D shapes. */
zSphere3D *zMultiShape3DBoundingBall(const zMultiShape3D *ms, zSphere3D *boundingball)
{
  zVec3DData data;

  if( zMultiShape3DVertData( ms, &data ) )
    zVec3DDataBoundingBall( &data, boundingball, NULL );
  else
    boundingball = NULL;
  zVec3DDataDestroy( &data );
  return boundingball;
}

/* convert a 3D octree to multiple 3D shapes. */
zMultiShape3D *zMultiShape3DFromOctree(zMultiShape3D *ms, const zVec3DOctree *octree, const zOpticalInfo *oi)
{
  zAABox3DList aabox_list;
  zAABox3DListCell *cp;
  int i, num;
  char box_name[BUFSIZ];

  zMultiShape3DInit( ms );
  zListInit( &aabox_list );
  if( ( num = zVec3DOctreeToAABox3DList( octree, &aabox_list ) ) == 0 ){
    ZRUNWARN( ZEO_WARN_MULTISHAPE_EMPTY_OCTREE );
    goto TERMINATE;
  }
  zMultiShape3DAllocShapeArray( ms, num );
  if( zMultiShape3DShapeNum(ms) != num ){
    ZALLOCERROR();
    goto FAILURE;
  }
  zMultiShape3DAllocOpticArray( ms, 1 );
  if( zMultiShape3DOpticNum(ms) != 1 ){
    ZALLOCERROR();
    goto FAILURE;
  }
  if( oi )
    zOpticalInfoClone( oi, zMultiShape3DOptic(ms,0) );
  else{
    zOpticalInfoInit( zMultiShape3DOptic(ms,0) );
    zNameSet( zMultiShape3DOptic(ms,0), "white" );
  }
  i = 0;
  zListForEach( &aabox_list, cp ){
    if( !zShape3DBoxCreateFromAABox( zMultiShape3DShape(ms,i), &cp->data ) ) goto FAILURE;
    sprintf( box_name, "box%d", i );
    zNameSet( zMultiShape3DShape(ms,i), box_name );
    zShape3DSetOptic( zMultiShape3DShape(ms,i), zMultiShape3DOptic(ms,0) );
    i++;
  }

 TERMINATE:
  zAABox3DListDestroy( &aabox_list );
  return ms;
 FAILURE:
  zMultiShape3DDestroy( ms );
  zAABox3DListDestroy( &aabox_list );
  return NULL;
}

/* parse ZTK format */

static void *_zMultiShape3DOpticFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  return zOpticalInfoFromZTK( zMultiShape3DOptic((zMultiShape3D*)obj,i), ztk ) ? obj : NULL;
}
static void *_zMultiShape3DTextureFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  return zTextureFromZTK( zMultiShape3DTexture((zMultiShape3D*)obj,i), ztk ) ? obj : NULL;
}
static void *_zMultiShape3DShapeFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  return zShape3DFromZTK( zMultiShape3DShape((zMultiShape3D*)obj,i),
    zMultiShape3DShapeArray((zMultiShape3D*)obj), zMultiShape3DOpticArray((zMultiShape3D*)obj), zMultiShape3DTextureArray((zMultiShape3D*)obj), ztk ) ? obj : NULL;
}

static bool _zMultiShape3DOpticFPrint(FILE *fp, int i, const void *obj){
  zOpticalInfoFPrintZTK( fp, zMultiShape3DOptic( (zMultiShape3D*)obj, i ) );
  return true;
}
static bool _zMultiShape3DTextureFPrint(FILE *fp, int i, const void *obj){
  zTextureFPrintZTK( fp, zMultiShape3DTexture( (zMultiShape3D*)obj, i ) );
  return true;
}
static bool _zMultiShape3DShapeFPrint(FILE *fp, int i, const void *obj){
  zShape3DFPrintZTK( fp, zMultiShape3DShape( (zMultiShape3D*)obj, i ) );
  return true;
}

static const ZTKPrp __ztk_prp_multishape[] = {
  { ZTK_TAG_ZEO_OPTIC,   -1, _zMultiShape3DOpticFromZTK,   _zMultiShape3DOpticFPrint },
  { ZTK_TAG_ZEO_TEXTURE, -1, _zMultiShape3DTextureFromZTK, _zMultiShape3DTextureFPrint },
  { ZTK_TAG_ZEO_SHAPE,   -1, _zMultiShape3DShapeFromZTK,   _zMultiShape3DShapeFPrint },
};

/* read multiple 3D shapes from a ZTK format processor. */
zMultiShape3D *zMultiShape3DFromZTK(zMultiShape3D *ms, ZTK *ztk)
{
  int num_optic, num_texture, num_shape;

  zMultiShape3DInit( ms );
  num_optic = ZTKCountTag( ztk, ZTK_TAG_ZEO_OPTIC );
  num_texture = ZTKCountTag( ztk, ZTK_TAG_ZEO_TEXTURE );
  num_shape = ZTKCountTag( ztk, ZTK_TAG_ZEO_SHAPE );
  zMultiShape3DAllocOpticArray( ms, num_optic );
  zMultiShape3DAllocTextureArray( ms, num_texture );
  zMultiShape3DAllocShapeArray( ms, num_shape );
  if( zMultiShape3DOpticNum(ms) != num_optic ||
      zMultiShape3DTextureNum(ms) != num_texture ||
      zMultiShape3DShapeNum(ms) != num_shape ) return NULL;
  if( zMultiShape3DShapeNum(ms) == 0 ){
    ZRUNWARN( ZEO_WARN_MULTISHAPE_EMPTY );
    return NULL;
  }
  _ZTKEvalTag( ms, NULL, ztk, __ztk_prp_multishape );
  return ms;
}

/* print multiple 3D shapes out to a file. */
void zMultiShape3DFPrintZTK(FILE *fp, const zMultiShape3D *ms)
{
  ZTKPrp *prp;
  size_t prpnum;

  prpnum = _ZTKPrpNum( __ztk_prp_multishape );
  if( !( prp = ZTKPrpDup( __ztk_prp_multishape, prpnum ) ) ){
    ZALLOCERROR();
    return;
  }
  ZTKPrpSetNum( prp, prpnum, ZTK_TAG_ZEO_OPTIC,   zMultiShape3DOpticNum(ms) );
  ZTKPrpSetNum( prp, prpnum, ZTK_TAG_ZEO_TEXTURE, zMultiShape3DTextureNum(ms) );
  ZTKPrpSetNum( prp, prpnum, ZTK_TAG_ZEO_SHAPE,   zMultiShape3DShapeNum(ms) );
  ZTKPrpTagFPrint( fp, (void *)ms, prp, prpnum );
  free( prp );
}

/* read multiple 3D shapes from a ZTK format file. */
zMultiShape3D *zMultiShape3DReadZTK(zMultiShape3D *ms, const char filename[])
{
  ZTK ztk;

  ZTKInit( &ztk );
  ZTKParse( &ztk, filename );
  ms = zMultiShape3DFromZTK( ms, &ztk );
  ZTKDestroy( &ztk );
  return ms;
}

/* write multiple 3D shapes to a ZTK format file. */
bool zMultiShape3DWriteZTK(const zMultiShape3D *ms, const char filename[])
{
  FILE *fp;

  if( !( fp = zOpenZTKFile( filename, "w" ) ) ){
    ZOPENERROR( filename );
    return false;
  }
  zMultiShape3DFPrintZTK( fp, ms );
  fclose( fp );
  return true;
}

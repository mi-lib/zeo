#include <zeo/zeo_multishape3d.h>

#define SHAPE_NUM 3
#define OPTIC_NUM 2
#define ADD_NUM   40 /* enough to reallocate an array more than once */

static void optic_create(zOpticalInfo *oi, double red, const char *name)
{
  zOpticalInfoCreateSimple( oi, red, 0.2, 0.3, (char *)name );
}

/* shape0 -> optic1, shape1 -> none, shape2 -> optic0 */
static bool multishape_create(zMultiShape3D *ms)
{
  zVec3D center;
  char name[BUFSIZ];
  int i;

  zMultiShape3DInit( ms );
  zMultiShape3DAllocOpticArray( ms, OPTIC_NUM );
  zMultiShape3DAllocTextureArray( ms, 1 );
  zMultiShape3DAllocShapeArray( ms, SHAPE_NUM );
  if( zMultiShape3DOpticNum(ms) != OPTIC_NUM || zMultiShape3DTextureNum(ms) != 1 || zMultiShape3DShapeNum(ms) != SHAPE_NUM ) return false;
  for( i=0; i<OPTIC_NUM; i++ ){
    sprintf( name, "optic%d", i );
    optic_create( zMultiShape3DOptic(ms,i), 0.1*i, name );
  }
  zTextureInit( zMultiShape3DTexture(ms,0) );
  zNameSet( zMultiShape3DTexture(ms,0), "texture0" );
  for( i=0; i<SHAPE_NUM; i++ ){
    zVec3DCreate( &center, 3*i, 0, 0 );
    zShape3DSphereCreate( zMultiShape3DShape(ms,i), &center, 1, 8 );
    sprintf( name, "shape%d", i );
    zNameSet( zMultiShape3DShape(ms,i), name );
  }
  zShape3DSetOptic( zMultiShape3DShape(ms,0), zMultiShape3DOptic(ms,1) );
  zShape3DSetOptic( zMultiShape3DShape(ms,2), zMultiShape3DOptic(ms,0) );
  return true;
}

void assert_find(void)
{
  zMultiShape3D ms;
  bool result_empty, result = true;

  zMultiShape3DInit( &ms );
  result_empty = !zMultiShape3DFindOptic( &ms, "optic0" ) && !zMultiShape3DFindTexture( &ms, "texture0" ) && !zMultiShape3DFindShape( &ms, "shape0" );
  if( !multishape_create( &ms ) ) result = false;
  if( zMultiShape3DFindOptic( &ms, "optic1" ) != zMultiShape3DOptic(&ms,1) ||
      zMultiShape3DFindOptic( &ms, "shape0" ) || zMultiShape3DFindOptic( &ms, NULL ) ) result = false;
  if( zMultiShape3DFindTexture( &ms, "texture0" ) != zMultiShape3DTexture(&ms,0) ||
      zMultiShape3DFindTexture( &ms, "optic0" ) || zMultiShape3DFindTexture( &ms, NULL ) ) result = false;
  if( zMultiShape3DFindShape( &ms, "shape2" ) != zMultiShape3DShape(&ms,2) ||
      zMultiShape3DFindShape( &ms, "optic0" ) || zMultiShape3DFindShape( &ms, NULL ) ) result = false;
  /* the first one of those with the same name */
  zNameFree( zMultiShape3DShape(&ms,2) );
  zNameSet( zMultiShape3DShape(&ms,2), "shape1" );
  if( zMultiShape3DFindShape( &ms, "shape1" ) != zMultiShape3DShape(&ms,1) ) result = false;
  zMultiShape3DDestroy( &ms );
  zAssert( zMultiShape3DFindOptic + zMultiShape3DFindTexture + zMultiShape3DFindShape, result );
  zAssert( zMultiShape3DFindOptic + zMultiShape3DFindTexture + zMultiShape3DFindShape (empty), result_empty );
}

void assert_add_optic(void)
{
  zMultiShape3D ms;
  zOpticalInfo oi, oi_ext, *optic;
  char name[BUFSIZ];
  int i;
  bool result_empty, result = true;

  /* add to empty multiple shapes */
  optic_create( &oi, 0.5, "red" );
  zMultiShape3DInit( &ms );
  result_empty = ( optic = zMultiShape3DAddOptic( &ms, &oi ) ) && optic == zMultiShape3DOptic(&ms,0) && zMultiShape3DOpticNum(&ms) == 1;
  zMultiShape3DDestroy( &ms );
  zOpticalInfoDestroy( &oi );
  /* references from shapes are kept */
  optic_create( &oi_ext, 0.9, "external" );
  if( !multishape_create( &ms ) ) result = false;
  zShape3DSetOptic( zMultiShape3DShape(&ms,1), &oi_ext );
  for( i=0; i<ADD_NUM; i++ ){
    sprintf( name, "added%d", i );
    optic_create( &oi, (double)i/ADD_NUM, name );
    zOpticalInfoSetIOR( &oi, 1.5 );
    if( !( optic = zMultiShape3DAddOptic( &ms, &oi ) ) || optic != zMultiShape3DOptic(&ms,OPTIC_NUM+i) ||
        zMultiShape3DOpticNum(&ms) != OPTIC_NUM+i+1 || zNamePtr(optic) == zNamePtr(&oi) || strcmp( zName(optic), name ) != 0 ||
        optic->diffuse.r != oi.diffuse.r || optic->ior != 1.5 ) result = false;
    zOpticalInfoDestroy( &oi );
    if( zShape3DOptic(zMultiShape3DShape(&ms,0)) != zMultiShape3DOptic(&ms,1) ||
        zShape3DOptic(zMultiShape3DShape(&ms,1)) != &oi_ext ||
        zShape3DOptic(zMultiShape3DShape(&ms,2)) != zMultiShape3DOptic(&ms,0) ) result = false;
  }
  if( strcmp( zName(zMultiShape3DOptic(&ms,0)), "optic0" ) != 0 || strcmp( zName(zMultiShape3DOptic(&ms,1)), "optic1" ) != 0 ) result = false;
  zMultiShape3DDestroy( &ms );
  zOpticalInfoDestroy( &oi_ext );
  zAssert( zMultiShape3DAddOptic (empty), result_empty );
  zAssert( zMultiShape3DAddOptic, result );
}

void assert_add_optic_dup(void)
{
  zMultiShape3D ms;
  zOpticalInfo oi, *buf;
  bool result_same = true, result_failure = true;

  if( !multishape_create( &ms ) ) result_same = false;
  buf = zMultiShape3DOpticBuf(&ms);
  /* that in the multiple shapes, and that with the same name and parameters */
  if( zMultiShape3DAddOptic( &ms, zMultiShape3DOptic(&ms,1) ) != zMultiShape3DOptic(&ms,1) ) result_same = false;
  optic_create( &oi, 0.1, "optic1" );
  if( zMultiShape3DAddOptic( &ms, &oi ) != zMultiShape3DOptic(&ms,1) ) result_same = false;
  /* that with the same name but different parameters */
  zEchoOff();
  zOpticalInfoSetOpacity( &oi, 0.5 );
  if( zMultiShape3DAddOptic( &ms, &oi ) ) result_failure = false;
  zOpticalInfoSetOpacity( &oi, 1 );
  zOpticalInfoSetReflectivity( &oi, 0, 0, 0.5 );
  if( zMultiShape3DAddOptic( &ms, &oi ) ) result_failure = false;
  zOpticalInfoDestroy( &oi );
  /* unnamed one */
  zOpticalInfoInit( &oi );
  if( zMultiShape3DAddOptic( &ms, &oi ) ) result_failure = false;
  zEchoOn();
  if( zMultiShape3DOpticBuf(&ms) != buf || zMultiShape3DOpticNum(&ms) != OPTIC_NUM ) result_same = result_failure = false;
  /* unnamed one in the multiple shapes */
  zNameFree( zMultiShape3DOptic(&ms,0) );
  if( zMultiShape3DAddOptic( &ms, zMultiShape3DOptic(&ms,0) ) != zMultiShape3DOptic(&ms,0) ) result_same = false;
  zMultiShape3DDestroy( &ms );
  zAssert( zMultiShape3DAddOptic (already added), result_same );
  zAssert( zMultiShape3DAddOptic (failure), result_failure );
}

void assert_set_shape_optic(void)
{
  zMultiShape3D ms;
  bool result = true;

  if( !multishape_create( &ms ) ) result = false;
  if( !zMultiShape3DSetShapeOptic( &ms, "shape1", "optic1" ) || zShape3DOptic(zMultiShape3DShape(&ms,1)) != zMultiShape3DOptic(&ms,1) ) result = false;
  if( !zMultiShape3DSetShapeOptic( &ms, "shape1", "optic0" ) || zShape3DOptic(zMultiShape3DShape(&ms,1)) != zMultiShape3DOptic(&ms,0) ) result = false;
  zEchoOff();
  if( zMultiShape3DSetShapeOptic( &ms, "shape1", "unknown" ) || zMultiShape3DSetShapeOptic( &ms, "unknown", "optic1" ) ||
      zMultiShape3DSetShapeOptic( &ms, "shape1", NULL ) || zMultiShape3DSetShapeOptic( &ms, NULL, "optic1" ) ) result = false;
  zEchoOn();
  if( zShape3DOptic(zMultiShape3DShape(&ms,0)) != zMultiShape3DOptic(&ms,1) ||
      zShape3DOptic(zMultiShape3DShape(&ms,1)) != zMultiShape3DOptic(&ms,0) ||
      zShape3DOptic(zMultiShape3DShape(&ms,2)) != zMultiShape3DOptic(&ms,0) ) result = false;
  zMultiShape3DDestroy( &ms );
  zAssert( zMultiShape3DSetShapeOptic, result );
}

/* check if the multiple shapes created by multishape_create() are unchanged. */
static bool multishape_is_unchanged(const zMultiShape3D *ms)
{
  return zMultiShape3DShapeNum(ms) == SHAPE_NUM && zMultiShape3DOpticNum(ms) == OPTIC_NUM && zMultiShape3DTextureNum(ms) == 1 &&
    zShape3DOptic(zMultiShape3DShape(ms,0)) == zMultiShape3DOptic(ms,1) &&
    zShape3DOptic(zMultiShape3DShape(ms,1)) == NULL &&
    zShape3DOptic(zMultiShape3DShape(ms,2)) == zMultiShape3DOptic(ms,0);
}

static void shape_create(zShape3D *shape, const char *name, zOpticalInfo *optic, zTexture *texture)
{
  zShape3DSphereCreate( shape, ZVEC3DZERO, 2, 8 );
  zNameSet( shape, name );
  zShape3DSetOptic( shape, optic );
  zShape3DSetTexture( shape, texture );
}

static void texture_create(zTexture *texture, const char *name)
{
  zTextureInit( texture );
  zTextureAlloc( texture, 3, 1 );
  zTextureSetCoord( texture, 0, 0, 0 );
  zTextureSetCoord( texture, 1, 1, 0 );
  zTextureSetCoord( texture, 2, 0, 1 );
  zTextureSetFace( texture, 0, zTextureCoord(texture,0), zTextureCoord(texture,1), zTextureCoord(texture,2) );
  zNameSet( texture, name );
}

void assert_add_shape(void)
{
  zMultiShape3D ms;
  zShape3D shape, *sp;
  zOpticalInfo oi;
  zTexture texture;
  char name[BUFSIZ];
  int i;
  bool result = true;

  if( !multishape_create( &ms ) ) result = false;
  zShape3DSetTexture( zMultiShape3DShape(&ms,0), zMultiShape3DTexture(&ms,0) );
  optic_create( &oi, 0.5, "added" ); /* shared by all the added shapes */
  for( i=0; i<ADD_NUM; i++ ){
    sprintf( name, "added%d", i );
    texture_create( &texture, name );
    shape_create( &shape, name, &oi, &texture );
    if( !( sp = zMultiShape3DAddShape( &ms, &shape ) ) || sp != zMultiShape3DShape(&ms,SHAPE_NUM+i) || sp->body == shape.body ||
        strcmp( zName(sp), name ) != 0 || zMultiShape3DShapeNum(&ms) != SHAPE_NUM+i+1 ) result = false;
    zShape3DDestroy( &shape );
    zTextureDestroy( &texture );
  }
  zOpticalInfoDestroy( &oi );
  if( zMultiShape3DOpticNum(&ms) != OPTIC_NUM+1 || zMultiShape3DTextureNum(&ms) != 1+ADD_NUM ) result = false;
  for( i=0; i<ADD_NUM; i++ ){
    sp = zMultiShape3DShape(&ms,SHAPE_NUM+i);
    if( zShape3DOptic(sp) != zMultiShape3DOptic(&ms,OPTIC_NUM) || zShape3DTexture(sp) != zMultiShape3DTexture(&ms,1+i) ||
        strcmp( zName(zShape3DTexture(sp)), zName(sp) ) != 0 || zTextureFaceCoord(zShape3DTexture(sp),0,1)->c.x != 1 ) result = false;
  }
  if( zShape3DOptic(zMultiShape3DShape(&ms,0)) != zMultiShape3DOptic(&ms,1) || zShape3DTexture(zMultiShape3DShape(&ms,0)) != zMultiShape3DTexture(&ms,0) ||
      zShape3DOptic(zMultiShape3DShape(&ms,1)) || zShape3DOptic(zMultiShape3DShape(&ms,2)) != zMultiShape3DOptic(&ms,0) ) result = false;
  /* a shape that refers to the optical information and the texture in the multiple shapes, and that without them */
  shape_create( &shape, "inside", zMultiShape3DOptic(&ms,1), zMultiShape3DTexture(&ms,0) );
  if( !( sp = zMultiShape3DAddShape( &ms, &shape ) ) || zShape3DOptic(sp) != zMultiShape3DOptic(&ms,1) || zShape3DTexture(sp) != zMultiShape3DTexture(&ms,0) ) result = false;
  zShape3DDestroy( &shape );
  shape_create( &shape, "none", NULL, NULL );
  if( !( sp = zMultiShape3DAddShape( &ms, &shape ) ) || zShape3DOptic(sp) || zShape3DTexture(sp) ) result = false;
  zShape3DDestroy( &shape );
  if( zMultiShape3DOpticNum(&ms) != OPTIC_NUM+1 || zMultiShape3DTextureNum(&ms) != 1+ADD_NUM ) result = false;
  zMultiShape3DDestroy( &ms );
  zAssert( zMultiShape3DAddShape, result );
}

static bool add_shape_fail(zMultiShape3D *ms, const char *name, zOpticalInfo *optic, zTexture *texture, bool empty)
{
  zShape3D shape;
  bool result;

  shape_create( &shape, name, optic, texture );
  if( empty ){
    shape.com->_destroy( shape.body );
    zFree( shape.body );
    shape.com = NULL;
  }
  result = !zMultiShape3DAddShape( ms, &shape ) && multishape_is_unchanged( ms );
  zShape3DDestroy( &shape );
  return result;
}

void assert_add_shape_failure(void)
{
  zMultiShape3D ms;
  zOpticalInfo oi_new, oi_dup, oi_noname;
  zTexture tex_new, tex_dup, tex_noname;
  bool result;

  result = multishape_create( &ms );
  optic_create( &oi_new, 0.5, "new" );
  optic_create( &oi_dup, 0.5, "optic0" );
  optic_create( &oi_noname, 0.5, NULL );
  texture_create( &tex_new, "new" );
  texture_create( &tex_dup, "texture0" );
  texture_create( &tex_noname, NULL );
  zEchoOff();
  if( !add_shape_fail( &ms, "shape1", &oi_new, &tex_new, false ) ) result = false;
  if( !add_shape_fail( &ms, NULL, &oi_new, &tex_new, false ) ) result = false;
  if( !add_shape_fail( &ms, "new", &oi_dup, &tex_new, false ) ) result = false;
  if( !add_shape_fail( &ms, "new", &oi_noname, &tex_new, false ) ) result = false;
  if( !add_shape_fail( &ms, "new", &oi_new, &tex_dup, false ) ) result = false;
  if( !add_shape_fail( &ms, "new", &oi_new, &tex_noname, false ) ) result = false;
  if( !add_shape_fail( &ms, "new", &oi_new, &tex_new, true ) ) result = false;
  zEchoOn();
  zMultiShape3DDestroy( &ms );
  zOpticalInfoDestroy( &oi_new );
  zOpticalInfoDestroy( &oi_dup );
  zOpticalInfoDestroy( &oi_noname );
  zTextureDestroy( &tex_new );
  zTextureDestroy( &tex_dup );
  zTextureDestroy( &tex_noname );
  zAssert( zMultiShape3DAddShape (failure), result );
}

/* sub0 -> new0 + sub, sub1 -> optic1 (shared), sub2 -> out of the both, sub3 -> none, sub4 -> optic0 of dest, sub5 -> new1 */
static void submultishape_create(zMultiShape3D *ms, zMultiShape3D *dest, zOpticalInfo *oi_ext)
{
  char name[BUFSIZ];
  int i;

  zMultiShape3DInit( ms );
  zMultiShape3DAllocOpticArray( ms, 3 );
  zMultiShape3DAllocTextureArray( ms, 1 );
  zMultiShape3DAllocShapeArray( ms, 6 );
  optic_create( zMultiShape3DOptic(ms,0), 0.7, "new0" );
  optic_create( zMultiShape3DOptic(ms,1), 0.1, "optic1" );
  optic_create( zMultiShape3DOptic(ms,2), 0.8, "new1" );
  texture_create( zMultiShape3DTexture(ms,0), "sub" );
  for( i=0; i<6; i++ ){
    sprintf( name, "sub%d", i );
    shape_create( zMultiShape3DShape(ms,i), name, NULL, NULL );
  }
  zShape3DSetOptic( zMultiShape3DShape(ms,0), zMultiShape3DOptic(ms,0) );
  zShape3DSetTexture( zMultiShape3DShape(ms,0), zMultiShape3DTexture(ms,0) );
  zShape3DSetOptic( zMultiShape3DShape(ms,1), zMultiShape3DOptic(ms,1) );
  zShape3DSetOptic( zMultiShape3DShape(ms,2), oi_ext );
  zShape3DSetOptic( zMultiShape3DShape(ms,4), zMultiShape3DOptic(dest,0) );
  zShape3DSetOptic( zMultiShape3DShape(ms,5), zMultiShape3DOptic(ms,2) );
}

void assert_merge(void)
{
  zMultiShape3D ms, subms, empty;
  zOpticalInfo oi_ext;
  zShape3D *sp;
  bool result, result_empty, result_failure = true;

  result = multishape_create( &ms );
  zShape3DSetTexture( zMultiShape3DShape(&ms,1), zMultiShape3DTexture(&ms,0) );
  optic_create( &oi_ext, 0.9, "external" );
  submultishape_create( &subms, &ms, &oi_ext );
  zMultiShape3DInit( &empty );
  result_empty = zMultiShape3DMerge( &ms, &empty ) == &ms && multishape_is_unchanged( &ms );
  /* failure */
  zEchoOff();
  if( zMultiShape3DMerge( &ms, &ms ) || !multishape_is_unchanged( &ms ) ) result_failure = false;
  zNameFree( zMultiShape3DShape(&subms,5) ); zNameSet( zMultiShape3DShape(&subms,5), "shape2" );
  if( zMultiShape3DMerge( &ms, &subms ) || !multishape_is_unchanged( &ms ) ) result_failure = false;
  zNameFree( zMultiShape3DShape(&subms,5) ); zNameSet( zMultiShape3DShape(&subms,5), "sub5" );
  zNameFree( zMultiShape3DOptic(&subms,2) ); zNameSet( zMultiShape3DOptic(&subms,2), "optic0" );
  if( zMultiShape3DMerge( &ms, &subms ) || !multishape_is_unchanged( &ms ) ) result_failure = false;
  zNameFree( zMultiShape3DOptic(&subms,2) ); zNameSet( zMultiShape3DOptic(&subms,2), "new1" );
  zNameFree( zMultiShape3DTexture(&subms,0) ); zNameSet( zMultiShape3DTexture(&subms,0), "texture0" );
  if( zMultiShape3DMerge( &ms, &subms ) || !multishape_is_unchanged( &ms ) ) result_failure = false;
  zNameFree( zMultiShape3DTexture(&subms,0) ); zNameSet( zMultiShape3DTexture(&subms,0), "sub" );
  zEchoOn();
  /* success */
  if( zMultiShape3DMerge( &ms, &subms ) != &ms ) result = false;
  zMultiShape3DDestroy( &subms );
  if( zMultiShape3DShapeNum(&ms) != SHAPE_NUM+6 || zMultiShape3DOpticNum(&ms) != OPTIC_NUM+2 || zMultiShape3DTextureNum(&ms) != 2 ) result = false;
  if( zShape3DOptic(zMultiShape3DShape(&ms,0)) != zMultiShape3DOptic(&ms,1) || zShape3DOptic(zMultiShape3DShape(&ms,1)) ||
      zShape3DOptic(zMultiShape3DShape(&ms,2)) != zMultiShape3DOptic(&ms,0) || zShape3DTexture(zMultiShape3DShape(&ms,1)) != zMultiShape3DTexture(&ms,0) ) result = false;
  if( !( sp = zMultiShape3DFindShape( &ms, "sub0" ) ) || sp != zMultiShape3DShape(&ms,SHAPE_NUM) || zShape3DOptic(sp) != zMultiShape3DFindOptic( &ms, "new0" ) ||
      zShape3DTexture(sp) != zMultiShape3DFindTexture( &ms, "sub" ) || zShape3DOptic(sp)->diffuse.r != (float)0.7 ) result = false;
  if( !( sp = zMultiShape3DFindShape( &ms, "sub1" ) ) || zShape3DOptic(sp) != zMultiShape3DOptic(&ms,1) || zShape3DTexture(sp) ) result = false;
  if( !( sp = zMultiShape3DFindShape( &ms, "sub2" ) ) || zShape3DOptic(sp) != &oi_ext ) result = false;
  if( !( sp = zMultiShape3DFindShape( &ms, "sub3" ) ) || zShape3DOptic(sp) ) result = false;
  if( !( sp = zMultiShape3DFindShape( &ms, "sub4" ) ) || zShape3DOptic(sp) != zMultiShape3DOptic(&ms,0) ) result = false;
  if( !( sp = zMultiShape3DFindShape( &ms, "sub5" ) ) || zShape3DOptic(sp) != zMultiShape3DFindOptic( &ms, "new1" ) || zShape3DOptic(sp)->diffuse.r != (float)0.8 ) result = false;
  /* merge to empty multiple shapes */
  if( zMultiShape3DMerge( &empty, &ms ) != &empty || zMultiShape3DShapeNum(&empty) != SHAPE_NUM+6 ||
      zShape3DOptic(zMultiShape3DShape(&empty,0)) != zMultiShape3DOptic(&empty,1) ) result_empty = false;
  zMultiShape3DDestroy( &ms );
  zMultiShape3DDestroy( &empty );
  zOpticalInfoDestroy( &oi_ext );
  zAssert( zMultiShape3DMerge, result );
  zAssert( zMultiShape3DMerge (empty), result_empty );
  zAssert( zMultiShape3DMerge (failure), result_failure );
}

/* create a list of boxes, where the depth of the i-th one is i+1. */
static bool ph3d_list_create(zPH3DList *list, int num)
{
  zPH3DListCell *cp;
  zBox3D box;
  int i;

  zListInit( list );
  for( i=0; i<num; i++ ){
    if( !( cp = zAlloc( zPH3DListCell, 1 ) ) ) return false;
    zBox3DCreateAlign( &box, ZVEC3DZERO, i+1, 1, 1 );
    zBox3DToPH( &box, &cp->data );
    zListInsertHead( list, cp );
  }
  return true;
}

/* check shapes converted from the list of boxes. */
static bool ph3d_list_is_converted(const zMultiShape3D *ms, int offset, const char *basename, int num, const zOpticalInfo *optic)
{
  zShape3D *shape;
  char name[BUFSIZ];
  int i;

  if( zMultiShape3DShapeNum(ms) != offset + num ) return false;
  for( i=0; i<num; i++ ){
    shape = zMultiShape3DShape(ms,offset+i);
    sprintf( name, "%s%d", basename, i );
    if( strcmp( zName(shape), name ) != 0 || shape->com != &zeo_shape3d_ph_com || !zIsTiny( zShape3DVolume(shape) - (i+1) ) ||
        !zPH3DIsClosed( zShape3DPH(shape) ) || zShape3DOptic(shape) != optic || zShape3DTexture(shape) ) return false;
  }
  return true;
}

void assert_ph3d_list(void)
{
  zMultiShape3D ms;
  zPH3DList list, list_empty;
  zOpticalInfo oi;
  zShape3D shape;
  bool result_from, result_add, result_failure = true;

  result_from = ph3d_list_create( &list, ADD_NUM );
  zListInit( &list_empty );
  optic_create( &oi, 0.5, "part" );
  /* convert */
  if( zMultiShape3DFromPH3DList( &ms, &list, "part", &oi ) != &ms || !ph3d_list_is_converted( &ms, 0, "part", ADD_NUM, zMultiShape3DOptic(&ms,0) ) ||
      zMultiShape3DOpticNum(&ms) != 1 || zShape3DOptic(zMultiShape3DShape(&ms,0)) == &oi ) result_from = false;
  zMultiShape3DDestroy( &ms );
  if( zMultiShape3DFromPH3DList( &ms, &list, "part", NULL ) != &ms || !ph3d_list_is_converted( &ms, 0, "part", ADD_NUM, NULL ) ||
      zMultiShape3DOpticNum(&ms) != 0 ) result_from = false;
  zMultiShape3DDestroy( &ms );
  if( zMultiShape3DFromPH3DList( &ms, &list_empty, "part", NULL ) != &ms || zMultiShape3DShapeNum(&ms) != 0 ) result_from = false;
  zMultiShape3DDestroy( &ms );
  /* add */
  result_add = multishape_create( &ms );
  if( zMultiShape3DAddPH3DList( &ms, &list, "a", &oi ) != &ms || !ph3d_list_is_converted( &ms, SHAPE_NUM, "a", ADD_NUM, zMultiShape3DOptic(&ms,OPTIC_NUM) ) ) result_add = false;
  if( zMultiShape3DAddPH3DList( &ms, &list, "b", &oi ) != &ms || !ph3d_list_is_converted( &ms, SHAPE_NUM+ADD_NUM, "b", ADD_NUM, zMultiShape3DOptic(&ms,OPTIC_NUM) ) ) result_add = false;
  if( zMultiShape3DAddPH3DList( &ms, &list, "c", zMultiShape3DOptic(&ms,1) ) != &ms || !ph3d_list_is_converted( &ms, SHAPE_NUM+2*ADD_NUM, "c", ADD_NUM, zMultiShape3DOptic(&ms,1) ) ) result_add = false;
  if( zMultiShape3DOpticNum(&ms) != OPTIC_NUM+1 || zShape3DOptic(zMultiShape3DShape(&ms,0)) != zMultiShape3DOptic(&ms,1) ) result_add = false;
  zMultiShape3DDestroy( &ms );
  /* failure */
  if( !multishape_create( &ms ) ) result_failure = false;
  zEchoOff();
  if( zMultiShape3DAddPH3DList( &ms, &list, "shape", &oi ) || !multishape_is_unchanged( &ms ) ) result_failure = false;
  if( zMultiShape3DAddPH3DList( &ms, &list, NULL, &oi ) || !multishape_is_unchanged( &ms ) ) result_failure = false;
  zNameFree( &oi ); zNameSet( &oi, "optic1" );
  if( zMultiShape3DAddPH3DList( &ms, &list, "part", &oi ) || !multishape_is_unchanged( &ms ) ) result_failure = false;
  zMultiShape3DDestroy( &ms );
  /* only the last shape is duplicated */
  zMultiShape3DInit( &ms );
  shape_create( &shape, "part39", NULL, NULL );
  if( !zMultiShape3DAddShape( &ms, &shape ) || zMultiShape3DAddPH3DList( &ms, &list, "part", &oi ) ||
      zMultiShape3DShapeNum(&ms) != 1 || zMultiShape3DOpticNum(&ms) != 0 ) result_failure = false;
  zShape3DDestroy( &shape );
  zMultiShape3DDestroy( &ms );
  zNameFree( &oi );
  if( zMultiShape3DFromPH3DList( &ms, &list, "part", &oi ) || zMultiShape3DShapeNum(&ms) != 0 ) result_failure = false;
  zEchoOn();
  zOpticalInfoDestroy( &oi );
  zPH3DListDestroy( &list );
  zAssert( zMultiShape3DFromPH3DList, result_from );
  zAssert( zMultiShape3DAddPH3DList, result_add );
  zAssert( zMultiShape3DAddPH3DList + zMultiShape3DFromPH3DList (failure), result_failure );
}

int main(void)
{
  assert_find();
  assert_add_optic();
  assert_add_optic_dup();
  assert_set_shape_optic();
  assert_add_shape();
  assert_add_shape_failure();
  assert_merge();
  assert_ph3d_list();
  return 0;
}

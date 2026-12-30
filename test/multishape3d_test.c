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

int main(void)
{
  assert_find();
  assert_add_optic();
  assert_add_optic_dup();
  assert_set_shape_optic();
  return 0;
}

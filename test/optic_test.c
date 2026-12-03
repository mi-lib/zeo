#include <zeo/zeo.h>

#define TEST_NUM 1000

bool check_rgb(const zRGB *rgb, double r, double g, double b)
{
  return zIsTol( rgb->r - r, ZRGB_TOL ) && zIsTol( rgb->g - g, ZRGB_TOL ) && zIsTol( rgb->b - b, ZRGB_TOL );
}

bool check_rgb_equal(const zRGB *rgb1, const zRGB *rgb2)
{
  return check_rgb( rgb1, rgb2->r, rgb2->g, rgb2->b );
}

bool check_optic_equal(const zOpticalInfo *oi1, const zOpticalInfo *oi2)
{
  return check_rgb_equal( &oi1->ambient, &oi2->ambient ) &&
         check_rgb_equal( &oi1->diffuse, &oi2->diffuse ) &&
         check_rgb_equal( &oi1->specular, &oi2->specular ) &&
         check_rgb_equal( &oi1->reflectivity, &oi2->reflectivity ) &&
         zIsTol( oi1->roughness - oi2->roughness, ZRGB_TOL ) &&
         zIsTol( oi1->opacity - oi2->opacity, ZRGB_TOL );
}

void rand_optic(zOpticalInfo *oi)
{
  zOpticalInfoInit( oi );
  zOpticalInfoSetAmbient( oi, zRandF(0,1), zRandF(0,1), zRandF(0,1) );
  zOpticalInfoSetDiffuse( oi, zRandF(0,1), zRandF(0,1), zRandF(0,1) );
  zOpticalInfoSetSpecular( oi, zRandF(0,1), zRandF(0,1), zRandF(0,1) );
  zOpticalInfoSetReflectivity( oi, zRandF(0,1), zRandF(0,1), zRandF(0,1) );
  zOpticalInfoSetRoughness( oi, zRandF(0,1) );
  zOpticalInfoSetOpacity( oi, zRandF(0,1) );
}

void assert_default(void)
{
  zOpticalInfo oi;

  zOpticalInfoInit( &oi );
  zAssert( zOpticalInfoInit,
    !zNamePtr(&oi) &&
    check_rgb( &oi.ambient, 1, 1, 1 ) && check_rgb( &oi.diffuse, 1, 1, 1 ) && check_rgb( &oi.specular, 1, 1, 1 ) &&
    zRGBIsZero( &oi.reflectivity ) && oi.roughness == 1 && oi.opacity == 1 );
  zOpticalInfoCreateSimple( &oi, 0.2, 0.4, 0.6, NULL );
  zAssert( zOpticalInfoCreateSimple,
    check_rgb( &oi.ambient, 0.1, 0.2, 0.3 ) && check_rgb( &oi.diffuse, 0.2, 0.4, 0.6 ) && zRGBIsZero( &oi.specular ) &&
    zRGBIsZero( &oi.reflectivity ) && oi.roughness == 1 && oi.opacity == 1 );
}

double limit01(double val){ return _zLimit( val, 0, 1 ); }

void assert_setter(void)
{
  zOpticalInfo oi;
  double r, g, b, val, ret;
  zRGB *rgb;
  int i;
  bool result_rgb = true, result_reflectivity = true, result_roughness = true, result_opacity = true, result_create = true;

  zOpticalInfoInit( &oi );
  for( i=0; i<TEST_NUM; i++ ){
    r = zRandF(-1,2); g = zRandF(-1,2); b = zRandF(-1,2);
    rgb = zOpticalInfoSetAmbient( &oi, r, g, b );
    if( rgb != &oi.ambient || !check_rgb( &oi.ambient, limit01(r), limit01(g), limit01(b) ) ) result_rgb = false;
    rgb = zOpticalInfoSetDiffuse( &oi, r, g, b );
    if( rgb != &oi.diffuse || !check_rgb( &oi.diffuse, limit01(r), limit01(g), limit01(b) ) ) result_rgb = false;
    rgb = zOpticalInfoSetSpecular( &oi, r, g, b );
    if( rgb != &oi.specular || !check_rgb( &oi.specular, limit01(r), limit01(g), limit01(b) ) ) result_rgb = false;
    rgb = zOpticalInfoSetReflectivity( &oi, r, g, b );
    if( rgb != &oi.reflectivity || !check_rgb( &oi.reflectivity, limit01(r), limit01(g), limit01(b) ) ) result_reflectivity = false;
    val = zRandF(-1,2);
    ret = zOpticalInfoSetRoughness( &oi, val );
    if( ret != limit01(val) || oi.roughness != limit01(val) ) result_roughness = false;
    ret = zOpticalInfoSetOpacity( &oi, val );
    if( ret != limit01(val) || oi.opacity != limit01(val) ) result_opacity = false;
    zOpticalInfoCreate( &oi, r, g, b, g, b, r, b, r, g, val, 1-val, NULL );
    if( !check_rgb( &oi.ambient, limit01(r), limit01(g), limit01(b) ) ||
        !check_rgb( &oi.diffuse, limit01(g), limit01(b), limit01(r) ) ||
        !check_rgb( &oi.specular, limit01(b), limit01(r), limit01(g) ) ||
        !zRGBIsZero( &oi.reflectivity ) ||
        oi.roughness != limit01(val) || oi.opacity != limit01(1-val) ) result_create = false;
  }
  zAssert( zOpticalInfoSetAmbient + zOpticalInfoSetDiffuse + zOpticalInfoSetSpecular, result_rgb );
  zAssert( zOpticalInfoSetReflectivity, result_reflectivity );
  zAssert( zOpticalInfoSetRoughness, result_roughness );
  zAssert( zOpticalInfoSetOpacity, result_opacity );
  zAssert( zOpticalInfoCreate (limited values), result_create );
}

void assert_shininess(void)
{
  zOpticalInfo oi;
  double n, r, r_prev;
  int i;
  bool result_inv = true, result_mono = true, result_setter = true;

  zAssert( zShininessToRoughness (special values),
    zShininessToRoughness( 0 ) == 1 && zShininessToRoughness( -1 ) == 1 &&
    zIsTiny( zShininessToRoughness( 30 ) - 0.5 ) );
  zAssert( zRoughnessToShininess (special values),
    zRoughnessToShininess( 1 ) == 0 && zRoughnessToShininess( 0 ) == HUGE_VAL &&
    zIsTiny( zRoughnessToShininess( 0.5 ) - 30 ) );
  for( r_prev=1, i=0; i<TEST_NUM; i++ ){
    n = 0.5 * i;
    r = zShininessToRoughness( n );
    if( r > r_prev || r <= 0 || r > 1 ) result_mono = false;
    if( !zIsTol( zRoughnessToShininess( r ) - n, zTOL*(n+1) ) ) result_inv = false;
    r_prev = r;
    zOpticalInfoInit( &oi );
    if( zOpticalInfoSetShininess( &oi, n ) != r || !zIsTol( zOpticalInfoShininess( &oi ) - n, zTOL*(n+1) ) )
      result_setter = false;
  }
  zAssert( zShininessToRoughness (monotonically decreasing and positive up to 1), result_mono );
  zAssert( zRoughnessToShininess (inverse of zShininessToRoughness), result_inv );
  zAssert( zOpticalInfoSetShininess + zOpticalInfoShininess, result_setter );
}

void assert_copy(void)
{
  zOpticalInfo src, dest;
  int i;
  bool result_copy = true, result_clone = true;

  for( i=0; i<TEST_NUM; i++ ){
    rand_optic( &src );
    zOpticalInfoInit( &dest );
    zOpticalInfoCopy( &src, &dest );
    if( !check_optic_equal( &src, &dest ) ) result_copy = false;
    zNameSet( &src, "test" );
    zOpticalInfoInit( &dest );
    if( !zOpticalInfoClone( &src, &dest ) || !check_optic_equal( &src, &dest ) || strcmp( zNamePtr(&dest), "test" ) != 0 )
      result_clone = false;
    zNameFree( &src );
    zNameFree( &dest );
  }
  zAssert( zOpticalInfoCopy, result_copy );
  zAssert( zOpticalInfoClone, result_clone );
}

void assert_mul(void)
{
  zOpticalInfo oi1, oi2, oi, id;
  int i;
  bool result = true, result_id = true;

  zOpticalInfoInit( &id );
  for( i=0; i<TEST_NUM; i++ ){
    rand_optic( &oi1 );
    rand_optic( &oi2 );
    zOpticalInfoMul( &oi1, &oi2, &oi );
    if( !check_rgb( &oi.ambient, oi1.ambient.r*oi2.ambient.r, oi1.ambient.g*oi2.ambient.g, oi1.ambient.b*oi2.ambient.b ) ||
        !check_rgb( &oi.diffuse, oi1.diffuse.r*oi2.diffuse.r, oi1.diffuse.g*oi2.diffuse.g, oi1.diffuse.b*oi2.diffuse.b ) ||
        !check_rgb( &oi.specular, oi1.specular.r*oi2.specular.r, oi1.specular.g*oi2.specular.g, oi1.specular.b*oi2.specular.b ) ||
        !check_rgb( &oi.reflectivity, oi1.reflectivity.r*oi2.reflectivity.r, oi1.reflectivity.g*oi2.reflectivity.g, oi1.reflectivity.b*oi2.reflectivity.b ) ||
        !zIsTiny( oi.roughness - oi1.roughness*oi2.roughness ) ||
        !zIsTiny( oi.opacity - oi1.opacity*oi2.opacity ) ) result = false;
    /* the initial set is the identity except the reflectivity */
    zOpticalInfoMul( &oi1, &id, &oi );
    zRGBCopy( &oi1.reflectivity, &oi.reflectivity );
    if( !check_optic_equal( &oi, &oi1 ) ) result_id = false;
  }
  zAssert( zOpticalInfoMul, result );
  zAssert( zOpticalInfoMul (identity), result_id );
}

void assert_blend(void)
{
  zOpticalInfo oi1, oi2, oi, oi_lim;
  double ratio;
  int i;
  bool result = true, result_end = true;

  for( i=0; i<TEST_NUM; i++ ){
    rand_optic( &oi1 );
    rand_optic( &oi2 );
    ratio = zRandF(0,1);
    zOpticalInfoBlend( &oi1, &oi2, ratio, &oi, NULL );
#define BLEND(m) ( ratio*oi1.m + (1-ratio)*oi2.m )
    if( !check_rgb( &oi.ambient, BLEND(ambient.r), BLEND(ambient.g), BLEND(ambient.b) ) ||
        !check_rgb( &oi.diffuse, BLEND(diffuse.r), BLEND(diffuse.g), BLEND(diffuse.b) ) ||
        !check_rgb( &oi.specular, BLEND(specular.r), BLEND(specular.g), BLEND(specular.b) ) ||
        !check_rgb( &oi.reflectivity, BLEND(reflectivity.r), BLEND(reflectivity.g), BLEND(reflectivity.b) ) ||
        !zIsTiny( oi.roughness - BLEND(roughness) ) ||
        !zIsTiny( oi.opacity - BLEND(opacity) ) ) result = false;
#undef BLEND
    zOpticalInfoBlend( &oi1, &oi2, 1, &oi, NULL );
    zOpticalInfoBlend( &oi1, &oi2, 2, &oi_lim, NULL ); /* ratio is limited to 1 */
    if( !check_optic_equal( &oi, &oi1 ) || !check_optic_equal( &oi_lim, &oi1 ) ) result_end = false;
    zOpticalInfoBlend( &oi1, &oi2, 0, &oi, NULL );
    zOpticalInfoBlend( &oi1, &oi2, -1, &oi_lim, NULL ); /* ratio is limited to 0 */
    if( !check_optic_equal( &oi, &oi2 ) || !check_optic_equal( &oi_lim, &oi2 ) ) result_end = false;
  }
  zAssert( zOpticalInfoBlend, result );
  zAssert( zOpticalInfoBlend (end points), result_end );
}

void assert_ztk(void)
{
  ZTK ztk;
  zOpticalInfo src, dest;
  int i;
  bool result = true;

  for( i=0; i<TEST_NUM; i++ ){
    rand_optic( &src );
    /* default values to be omitted in the output */
    if( i % 2 == 0 ) zOpticalInfoSetReflectivity( &src, 0, 0, 0 );
    if( i % 3 == 0 ) zOpticalInfoSetRoughness( &src, 1 );
    if( i % 5 == 0 ) zOpticalInfoSetOpacity( &src, 1 );
    zNameSet( &src, "test" );
    ZTKInit( &ztk );
    ZTKAddTag( &ztk, ZTK_TAG_ZEO_OPTIC );
    zOpticalInfoToZTK( &src, &ztk );
    ZTKTagRewind( &ztk );
    if( !zOpticalInfoFromZTK( &dest, &ztk ) || !check_optic_equal( &src, &dest ) || strcmp( zNamePtr(&dest), "test" ) != 0 )
      result = false;
    ZTKDestroy( &ztk );
    zNameFree( &src );
    zNameFree( &dest );
  }
  zAssert( zOpticalInfoToZTK + zOpticalInfoFromZTK, result );
}

zOpticalInfo *optic_from_keys(zOpticalInfo *oi, const char *keyval[][4], int num)
{
  ZTK ztk;
  int i, j;

  ZTKInit( &ztk );
  ZTKAddTag( &ztk, ZTK_TAG_ZEO_OPTIC );
  for( i=0; i<num; i++ ){
    ZTKAddKey( &ztk, keyval[i][0] );
    for( j=1; j<4 && keyval[i][j]; j++ )
      ZTKAddVal( &ztk, keyval[i][j] );
  }
  ZTKTagRewind( &ztk );
  oi = zOpticalInfoFromZTK( oi, &ztk );
  ZTKDestroy( &ztk );
  return oi;
}

void assert_ztk_key(void)
{
  zOpticalInfo oi;
  const char *keyval_legacy[][4] = {
    { "name", "legacy", NULL, NULL },
    { "shininess", "30", NULL, NULL },
    { "esr", "1", NULL, NULL },
    { "alpha", "0.5", NULL, NULL },
  };
  const char *keyval_limit[][4] = {
    { "name", "limit", NULL, NULL },
    { "ambient", "1.5", "-0.2", "0.5" },
    { "reflectivity", "2", "0.3", "-1" },
    { "roughness", "1.7", NULL, NULL },
    { "opacity", "-0.2", NULL, NULL },
  };

  zAssert( zOpticalInfoFromZTK (legacy keys shininess, esr and alpha),
    optic_from_keys( &oi, keyval_legacy, sizeof(keyval_legacy)/sizeof(keyval_legacy[0]) ) &&
    zIsTiny( oi.roughness - 0.5 ) && zIsTiny( oi.opacity - 0.5 ) && zRGBIsZero( &oi.reflectivity ) );
  zNameFree( &oi );
  zAssert( zOpticalInfoFromZTK (limited values),
    optic_from_keys( &oi, keyval_limit, sizeof(keyval_limit)/sizeof(keyval_limit[0]) ) &&
    check_rgb( &oi.ambient, 1, 0, 0.5 ) && check_rgb( &oi.reflectivity, 1, 0.3, 0 ) &&
    oi.roughness == 1 && oi.opacity == 0 );
  zNameFree( &oi );
}

int main(void)
{
  zRandInit();
  assert_default();
  assert_setter();
  assert_shininess();
  assert_copy();
  assert_mul();
  assert_blend();
  assert_ztk();
  assert_ztk_key();
  return EXIT_SUCCESS;
}

#include <zeo/zeo_multishape3d.h>

#define TEST_ZTK "texture_test.ztk"

#define COORD_NUM 4
#define FACE_NUM  2

static void texture_create(zTexture *texture)
{
  zTextureInit( texture );
  zTextureAlloc( texture, COORD_NUM, FACE_NUM );
  zTextureSetCoord( texture, 0, 0, 0 );
  zTextureSetCoord( texture, 1, 1, 0 );
  zTextureSetCoord( texture, 2, 1, 1 );
  zTextureSetCoord( texture, 3, 0, 1 );
  zTextureSetFace( texture, 0, zTextureCoord(texture,0), zTextureCoord(texture,1), zTextureCoord(texture,2) );
  zTextureSetFace( texture, 1, zTextureCoord(texture,0), zTextureCoord(texture,2), zTextureCoord(texture,3) );
  zNameSet( texture, "tex" );
  texture->type = ZTEXTURE_BUMP;
  texture->id = 1;
  texture->id_bump = 2;
  texture->width = 32;
  texture->height = 16;
  texture->depth = 0.5;
}

static bool texture_is_cloned(const zTexture *org, const zTexture *cln)
{
  int i, j;

  if( strcmp( zName(cln), zName(org) ) != 0 || cln->id != org->id || cln->id_bump != org->id_bump ||
      cln->type != org->type || cln->width != org->width || cln->height != org->height || cln->depth != org->depth ) return false;
  if( zTextureCoordNum(cln) != zTextureCoordNum(org) || zTextureFaceNum(cln) != zTextureFaceNum(org) ) return false;
  if( zTextureCoordBuf(cln) == zTextureCoordBuf(org) ) return false;
  for( i=0; i<zTextureCoordNum(org); i++ )
    if( !zVec2DMatch( zTextureCoord(org,i), zTextureCoord(cln,i) ) ) return false;
  for( i=0; i<zTextureFaceNum(org); i++ )
    for( j=0; j<3; j++ )
      if( zTextureFaceCoord(cln,i,j) - zTextureCoordBuf(cln) != zTextureFaceCoord(org,i,j) - zTextureCoordBuf(org) ) return false;
  return true;
}

void assert_texture_clone(void)
{
  zTexture org, cln;
  bool result_nofile, result_file, result_empty;

  texture_create( &org );
  result_nofile = zTextureClone( &org, &cln ) && texture_is_cloned( &org, &cln ) && !cln.filename;
  zTextureDestroy( &cln );
  org.filename = zStrClone( "tex.png" );
  result_file = zTextureClone( &org, &cln ) && texture_is_cloned( &org, &cln ) &&
    cln.filename != org.filename && strcmp( cln.filename, org.filename ) == 0;
  zTextureDestroy( &cln );
  zTextureDestroy( &org );
  result_empty = zTextureClone( &org, &cln ) && zTextureCoordNum(&cln) == 0 && zTextureFaceNum(&cln) == 0;
  zTextureDestroy( &cln );
  zAssert( zTextureClone, result_file );
  zAssert( zTextureClone (without an image file), result_nofile );
  zAssert( zTextureClone (empty texture), result_empty );
}

void assert_multishape_clone_texture(void)
{
  zMultiShape3D org, *cln;
  zTexture texture;
  zVec3D center;
  bool result;

  texture_create( &texture );
  zMultiShape3DInit( &org );
  zMultiShape3DAllocTextureArray( &org, 2 );
  zMultiShape3DAllocShapeArray( &org, 3 );
  texture_create( zMultiShape3DTexture(&org,0) );
  texture_create( zMultiShape3DTexture(&org,1) );
  zMultiShape3DTexture(&org,1)->id = 10;
  zVec3DZero( &center );
  zShape3DSphereCreate( zMultiShape3DShape(&org,0), &center, 1, 8 );
  zShape3DSphereCreate( zMultiShape3DShape(&org,1), &center, 2, 8 );
  zShape3DSphereCreate( zMultiShape3DShape(&org,2), &center, 3, 8 );
  zShape3DSetTexture( zMultiShape3DShape(&org,0), zMultiShape3DTexture(&org,1) );
  zShape3DSetTexture( zMultiShape3DShape(&org,1), NULL );
  zShape3DSetTexture( zMultiShape3DShape(&org,2), &texture ); /* a texture out of the multiple shapes */
  cln = zMultiShape3DClone( &org );
  zMultiShape3DDestroy( &org );
  result = cln &&
    zShape3DTexture(zMultiShape3DShape(cln,0)) == zMultiShape3DTexture(cln,1) &&
    zShape3DTexture(zMultiShape3DShape(cln,0))->id == 10 &&
    !zShape3DTexture(zMultiShape3DShape(cln,1)) &&
    zShape3DTexture(zMultiShape3DShape(cln,2)) == &texture;
  zMultiShape3DDestroy( cln );
  zFree( cln );
  zTextureDestroy( &texture );
  zAssert( zMultiShape3DClone (texture), result );
}

static bool texture_read_ztk(zTexture *texture)
{
  ZTK ztk;
  bool result;

  ZTKInit( &ztk );
  result = ZTKParse( &ztk, TEST_ZTK ) && zTextureFromZTK( texture, &ztk );
  ZTKDestroy( &ztk );
  remove( TEST_ZTK );
  return result;
}

static int read_count = 0;

static bool texture_read_dummy(zTexture *texture, const char *filename)
{
  read_count++;
  return true;
}

void assert_texture_ztk_nofile(void)
{
  zTexture src, dest;
  FILE *fp;
  bool result;

  zTextureSetReadFunc( texture_read_dummy );
  zTextureSetBumpReadFunc( texture_read_dummy );
  texture_create( &src );
  if( !( fp = fopen( TEST_ZTK, "w" ) ) ){
    ZOPENERROR( TEST_ZTK );
    zTextureDestroy( &src );
    return;
  }
  fprintf( fp, "[%s]\n", ZTK_TAG_ZEO_TEXTURE );
  zTextureFPrintZTK( fp, &src );
  fclose( fp );
  result = texture_read_ztk( &dest ) && !dest.filename && read_count == 0 &&
    zTextureCoordNum(&dest) == COORD_NUM && zTextureFaceNum(&dest) == FACE_NUM;
  zTextureDestroy( &src );
  zTextureDestroy( &dest );
  zAssert( zTextureFPrintZTK + zTextureFromZTK (without an image file), result );
}

void assert_texture_ztk_invalid_face(void)
{
  const char *face[] = { "-1 1 2", "0 -1 2", "0 1 -1", "3 1 2", "0 3 2", "0 1 3" };
  zTexture texture;
  FILE *fp;
  int i;
  bool result = true;

  eprintf( "The following error messages are expected.\n" );
  for( i=0; i<6; i++ ){
    if( !( fp = fopen( TEST_ZTK, "w" ) ) ){
      ZOPENERROR( TEST_ZTK );
      return;
    }
    fprintf( fp, "[%s]\ncoord: 0 0 0\ncoord: 1 1 0\ncoord: 2 1 1\nface: %s\n", ZTK_TAG_ZEO_TEXTURE, face[i] );
    fclose( fp );
    if( texture_read_ztk( &texture ) ) result = false;
    zTextureDestroy( &texture );
  }
  zAssert( zTextureFromZTK (invalid face), result );
}

int main(int argc, char *argv[])
{
  assert_texture_clone();
  assert_multishape_clone_texture();
  assert_texture_ztk_nofile();
  assert_texture_ztk_invalid_face();
  return 0;
}

#include <zeo/zeo_render_texture.h>

#define COORD_NUM 4
#define FACE_NUM  2

#define TEST_ZTK "cpp_texture_test.ztk"

void texture_set(zTexture &texture)
{
  texture.setCoord( 0, 0, 0 );
  texture.setCoord( 1, 1, 0 );
  texture.setCoord( 2, 1, 1 );
  texture.setCoord( 3, 0, 1 );
  texture.setFace( 0, texture.coord.get(0), texture.coord.get(1), texture.coord.get(2) );
  texture.setFace( 1, texture.coord.get(0), texture.coord.get(2), texture.coord.get(3) );
  zNameSet( &texture, "tex" );
  texture.filename = zStrClone( "tex.png" );
}

bool texture_check(const zTexture &texture)
{
  const double u[COORD_NUM][2] = { { 0, 0 }, { 1, 0 }, { 1, 1 }, { 0, 1 } };
  const int f[FACE_NUM][3] = { { 0, 1, 2 }, { 0, 2, 3 } };

  if( texture.coordNum() != COORD_NUM || texture.faceNum() != FACE_NUM ) return false;
  if( strcmp( zName(&texture), "tex" ) != 0 || !texture.filename || strcmp( texture.filename, "tex.png" ) != 0 ) return false;
  for( int i=0; i<COORD_NUM; i++ )
    if( zTextureCoord(&texture,i)->e[0] != u[i][0] || zTextureCoord(&texture,i)->e[1] != u[i][1] ) return false;
  for( int i=0; i<FACE_NUM; i++ )
    for( int j=0; j<3; j++ )
      if( zTextureFaceCoord(&texture,i,j) != zTextureCoord(&texture,f[i][j]) ) return false;
  return true;
}

bool texture_is_empty(const zTexture &texture)
{
  return texture.coordNum() == 0 && texture.faceNum() == 0 && !zNamePtr(&texture) && !texture.filename &&
    texture.id == 0 && texture.width == 0 && texture.height == 0 && texture.depth == 1.0;
}

zTexture texture_generate()
{
  zTexture texture( COORD_NUM, FACE_NUM );
  texture_set( texture );
  return texture;
}

void assert_texture_construct()
{
  zTexture empty, texture( COORD_NUM, FACE_NUM );
  bool result = false;

  zAssert( C++::zTexture::zTexture (empty), texture_is_empty( empty ) );
  texture_set( texture );
  zAssert( C++::zTexture::setCoord + setFace, texture_check( texture ) &&
    !texture.setCoord( COORD_NUM, 0, 0 ) && !texture.setCoord( -1, 0, 0 ) &&
    !texture.setFace( FACE_NUM, NULL, NULL, NULL ) );
  try{
    zTexture invalid( 0, FACE_NUM );
  } catch( const std::invalid_argument & ){
    result = true;
  }
  zAssert( C++::zTexture::zTexture (invalid size), result );
}

void assert_texture_alloc()
{
  zTexture texture( 10, 5 );

  bool result = texture.alloc( COORD_NUM, FACE_NUM ) == &texture;
  texture_set( texture );
  zAssert( C++::zTexture::alloc (reallocation), result && texture_check( texture ) );
  texture.destroy();
  zAssert( C++::zTexture::destroy, texture_is_empty( texture ) );
}

void assert_texture_move()
{
  zTexture src( COORD_NUM, FACE_NUM );

  texture_set( src );
  src.id = 3;
  src.width = 32;
  zTexture dest( std::move( src ) );
  zAssert( C++::zTexture::zTexture (move), texture_check( dest ) && dest.id == 3 && dest.width == 32 && texture_is_empty( src ) );
  zTexture ret = texture_generate();
  zAssert( C++::zTexture (returned value), texture_check( ret ) );
}

void assert_texture_clone()
{
  zTexture cln( 10, 5 );
  zNameSet( &cln, "previous" );
  {
    zTexture org( COORD_NUM, FACE_NUM );
    texture_set( org );
    cln.clone( org );
  } /* org is destroyed */
  zAssert( C++::zTexture::clone, texture_check( cln ) );
  zAssert( C++::zTexture::clone (itself), cln.clone( cln ) == &cln && texture_check( cln ) );
}

bool texture_read_dummy(zTexture *texture, const char *filename)
{
  texture->width = 32;
  texture->height = 16;
  return strcmp( filename, "tex.png" ) == 0;
}

bool texture_bump_read_dummy(zTexture *texture, const char *filename)
{
  texture->id_bump = 1;
  return strcmp( filename, "tex.png" ) == 0;
}

void assert_texture_read()
{
  zTexture texture;

  bool result = !zTexture::readFuncIsAssigned() && !zTexture::bumpReadFuncIsAssigned() &&
    !texture.readFile( "tex.png" ) && !texture.bumpReadFile( "tex.png" );
  zTexture::setReadFunc( texture_read_dummy );
  zTexture::setBumpReadFunc( texture_bump_read_dummy );
  zAssert( C++::zTexture::readFile + bumpReadFile, result &&
    zTexture::readFuncIsAssigned() && zTexture::bumpReadFuncIsAssigned() &&
    texture.readFile( "tex.png" ) && texture.width == 32 && texture.height == 16 &&
    texture.bumpReadFile( "tex.png" ) && texture.id_bump == 1 );
}

void assert_texture_ztk()
{
  zTexture src( COORD_NUM, FACE_NUM ), dest( 10, 5 );
  ZTK ztk;
  FILE *fp;

  texture_set( src );
  src.type = ZTEXTURE_BUMP;
  src.depth = 0.5;
  if( !( fp = fopen( TEST_ZTK, "w" ) ) ){
    ZOPENERROR( TEST_ZTK );
    return;
  }
  fprintf( fp, "[%s]\n", ZTK_TAG_ZEO_TEXTURE );
  src.fprintZTK( fp );
  fclose( fp );
  bool result = ztk.parse( TEST_ZTK ) && dest.fromZTK( &ztk ) == &dest;
  remove( TEST_ZTK );
  zAssert( C++::zTexture::fromZTK + fprintZTK, result && texture_check( dest ) &&
    dest.type == ZTEXTURE_BUMP && dest.depth == 0.5 && dest.id_bump == 1 );
}

int main(void)
{
  assert_texture_construct();
  assert_texture_alloc();
  assert_texture_move();
  assert_texture_clone();
  assert_texture_read();
  assert_texture_ztk();
  return 0;
}

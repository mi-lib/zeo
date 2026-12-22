#include <zeo/zeo.h>

#define N 40
#define N_NAN 3 /* every N_NAN-th point is invalid */

static bool point_is_valid(int i){ return i % N_NAN != 1; }

/* a point in the coordinate frame of the sensor */
static void point_create(int i, float p[3])
{
  p[0] = i + 0.5;
  p[1] = -2 * i;
  p[2] = point_is_valid( i ) ? 3 * i - 0.25 : HUGE_VAL - HUGE_VAL;
}

/* header of a PCD file with a viewpoint at (1,2,3) rotated by 90 degrees about z-axis */
static void write_header(FILE *fp, const char *format)
{
  fprintf( fp, "# test data\nVERSION .7\nFIELDS label x y z\nSIZE 1 4 4 4\nTYPE U F F F\nCOUNT 1 1 1 1\n" );
  fprintf( fp, "WIDTH %d\nHEIGHT 2\nVIEWPOINT 1 2 3 %.17g 0 0 %.17g\nPOINTS %d\nDATA %s\n", N/2, sqrt(0.5), sqrt(0.5), N, format );
}

static void write_ascii(FILE *fp)
{
  float p[3];
  int i;

  for( i=0; i<N; i++ ){
    point_create( i, p );
    if( point_is_valid( i ) )
      fprintf( fp, "%d %.10g %.10g %.10g\n", i, p[0], p[1], p[2] );
    else
      fprintf( fp, "%d %.10g %.10g nan\n", i, p[0], p[1] );
  }
  fprintf( fp, "\n" ); /* a blank line must be ignored. */
}

static void write_binary(FILE *fp)
{
  float p[3];
  byte label;
  int i;

  for( i=0; i<N; i++ ){
    point_create( i, p );
    label = i;
    fwrite( &label, 1, 1, fp );
    fwrite( p, sizeof(float), 3, fp );
  }
}

/* data are stored for each field, and compressed only by literal runs of LZF.
 * the last lack bytes are omitted. */
static void write_binary_compressed(FILE *fp, int lack)
{
  byte src[N*13], dest[N*13*2];
  float p[3];
  uint32_t size_src, size_dest = 0;
  int i, j, run;

  for( i=0; i<N; i++ ){
    point_create( i, p );
    src[i] = i;
    for( j=0; j<3; j++ )
      memcpy( &src[N+(j*N+i)*4], &p[j], 4 );
  }
  size_src = N*13 - lack;
  for( i=0; i<(int)size_src; i+=run ){
    run = zMin( (int)size_src - i, 32 );
    dest[size_dest++] = run - 1;
    memcpy( &dest[size_dest], &src[i], run );
    size_dest += run;
  }
  fwrite( &size_dest, sizeof(uint32_t), 1, fp );
  fwrite( &size_src, sizeof(uint32_t), 1, fp );
  fwrite( dest, 1, size_dest, fp );
}

/* points must be transformed by the viewpoint, and invalid points must be removed. */
static bool check_read(FILE *fp)
{
  zVec3DData data;
  zVec3D *v, ans;
  float p[3];
  int i;
  bool result = true;

  rewind( fp );
  if( !zVec3DDataFReadPCD( fp, &data ) ) return false;
  zVec3DDataRewind( &data );
  for( i=0; i<N; i++ ){
    if( !point_is_valid( i ) ) continue;
    point_create( i, p );
    zVec3DCreate( &ans, 1-p[1], 2+p[0], 3+p[2] );
    if( !( v = zVec3DDataFetch( &data ) ) || zVec3DDist( v, &ans ) > zTOL ){
      result = false;
      break;
    }
  }
  if( zVec3DDataFetch( &data ) ) result = false;
  zVec3DDataDestroy( &data );
  return result;
}

void assert_pcd_read(void)
{
  FILE *fp;

  fp = tmpfile();
  write_header( fp, "ascii" );
  write_ascii( fp );
  zAssert( zVec3DDataFReadPCD (ascii), check_read( fp ) );
  fclose( fp );

  fp = tmpfile();
  write_header( fp, "binary" );
  write_binary( fp );
  zAssert( zVec3DDataFReadPCD (binary), check_read( fp ) );
  fclose( fp );

  fp = tmpfile();
  write_header( fp, "binary_compressed" );
  write_binary_compressed( fp, 0 );
  zAssert( zVec3DDataFReadPCD (binary_compressed), check_read( fp ) );
  fclose( fp );
}

void assert_pcd_read_short(void)
{
  zVec3DData data;
  FILE *fp;
  bool ret;

  fp = tmpfile();
  write_header( fp, "binary_compressed" );
  write_binary_compressed( fp, 10 );
  rewind( fp );
  zEchoOff();
  ret = zVec3DDataFReadPCD( fp, &data );
  zEchoOn();
  zVec3DDataDestroy( &data );
  fclose( fp );
  zAssert( zVec3DDataFReadPCD (binary_compressed - short of data), !ret );
}

static bool check_write_read(const char *format)
{
  zVec3DData src, dest;
  zVec3D v, *vs, *vd;
  FILE *fp;
  int i;
  bool result;

  zVec3DDataInitArray( &src, N );
  for( i=0; i<N; i++ )
    zVec3DDataAdd( &src, zVec3DCreate( &v, zRandF(-10,10), zRandF(-10,10), zRandF(-10,10) ) );
  fp = tmpfile();
  result = zVec3DDataFWritePCD( fp, &src, format );
  rewind( fp );
  result = zVec3DDataFReadPCD( fp, &dest ) && result;
  fclose( fp );
  if( zVec3DDataSize( &dest ) != N ) result = false;
  zVec3DDataRewind( &src );
  zVec3DDataRewind( &dest );
  while( ( vs = zVec3DDataFetch( &src ) ) && ( vd = zVec3DDataFetch( &dest ) ) )
    if( zVec3DDist( vs, vd ) > 1.0e-7 ) result = false; /* ascii format has 10 digits. */
  zVec3DDataDestroy( &src );
  zVec3DDataDestroy( &dest );
  return result;
}

void assert_pcd_write_read(void)
{
  zAssert( zVec3DDataFWritePCD + zVec3DDataFReadPCD (ascii), check_write_read( "ascii" ) );
  zAssert( zVec3DDataFWritePCD + zVec3DDataFReadPCD (binary), check_write_read( "binary" ) );
}

int main(int argc, char *argv[])
{
  zRandInit();
  assert_pcd_read();
  assert_pcd_read_short();
  assert_pcd_write_read();
  return 0;
}

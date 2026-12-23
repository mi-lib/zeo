#include <zeo/zeo_frame2d.h>

void frame2d_gen_rand(zFrame2D &f)
{
  zMat2D att;
  att.createAngle( zRandF(-zPI,zPI) );
  f.create( zVec2D( zRandF(-10,10), zRandF(-10,10) ), att );
}

void vec_gen_rand(zVec2D &v)
{
  v.create( zRandF(-10,10), zRandF(-10,10) );
}

bool check_vec(const zVec2D &v1, const zVec2D &v2)
{
  zVec2D e = v1 - v2;
  if( e.isTol() ) return true;
  eprintf( "(error): " );
  zVec2DFPrint( stderr, &e );
  return false;
}

void assert_frame2d_cascade()
{
  const int n = 100;
  bool result1 = true, result2 = true, result3 = true, result4 = true;

  for(int i=0; i<n; i++ ){
    zFrame2D f1; frame2d_gen_rand( f1 );
    zFrame2D f2; frame2d_gen_rand( f2 );
    zVec2D v;    vec_gen_rand( v );
    zVec2D v_ans = f1.xform( f2.xform( v ) );
    if( !check_vec( ( f1 * f2 ).xform( v ), v_ans ) ) result1 = false;
    if( !check_vec( f1 * f2 * v, v_ans ) ) result2 = false;
    if( !check_vec( f1.cascade( f2 ).xform( v ), v_ans ) ) result3 = false;
    zFrame2D f3 = f1;
    f3 *= f2;
    if( !check_vec( f3.xform( v ), v_ans ) ) result4 = false;
  }
  zAssert( C++::zFrame2D (operator* stepwise), result1 );
  zAssert( C++::zFrame2D (operator* batch), result2 );
  zAssert( C++::zFrame2D (cascade), result3 );
  zAssert( C++::zFrame2D (operator*=), result4 );
}

void assert_frame2d_xform()
{
  const int n = 100;
  bool result = true;

  for(int i=0; i<n; i++ ){
    zFrame2D f1; frame2d_gen_rand( f1 );
    zFrame2D f2; frame2d_gen_rand( f2 );
    zFrame2D df;
    zVec2D v;    vec_gen_rand( v );
    zFrame2DXform( &f1, &f2, &df );
    if( !check_vec( f1.inv() * f2 * v, df * v ) ) result = false;
  }
  zAssert( C++::zFrame2D (equivalent xform), result );
}

int main()
{
  zRandInit();
  assert_frame2d_cascade();
  assert_frame2d_xform();
  return 0;
}

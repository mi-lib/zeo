#include <zeo/zeo_render_color.h>

#define N   1000
#define TOL 1.0e-5

bool rgb_is_near(const zRGB &rgb, float r, float g, float b)
{
  return zIsTol( rgb.r - r, TOL ) && zIsTol( rgb.g - g, TOL ) && zIsTol( rgb.b - b, TOL );
}

void assert_grayscale(void)
{
  zRGB rgb( 0.2, 0.4, 0.9 );

  zAssert( C++::zRGB::grayscale + grayscalize,
    zIsTol( rgb.grayscale() - 0.5, TOL ) && rgb.grayscalize() == &rgb && rgb_is_near( rgb, 0.5, 0.5, 0.5 ) );
}

void assert_hsv(void)
{
  zHSV hsv, hsv2( 120, 1, 0.5 );
  zRGB rgb;
  bool result;

  result = hsv.hue == 0 && hsv.sat == 0 && hsv.val == 0 && rgb_is_near( hsv2.toRGB(), 0, 0.5, 0 ) &&
    hsv.set( 240, 0.5, 1 ) == &hsv && hsv.toRGB( &rgb ) == &rgb && rgb_is_near( rgb, 0.5, 0.5, 1 );
  for( int i=0; i<N; i++ ){
    rgb.set( zRandF(0,1), zRandF(0,1), zRandF(0,1) );
    if( hsv.fromRGB( rgb ) != &hsv || !rgb_is_near( hsv.toRGB(), rgb.r, rgb.g, rgb.b ) ||
        hsv2.fromRGB( &rgb ) != &hsv2 || hsv2.hue != hsv.hue || hsv2.sat != hsv.sat || hsv2.val != hsv.val ) result = false;
  }
  zAssert( C++::zHSV, result );
}

int main(void)
{
  zRandInit();
  assert_grayscale();
  assert_hsv();
  return 0;
}

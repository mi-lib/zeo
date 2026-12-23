#include <zeo/zeo_mat2d.h>

void assert_mat2d_transpose()
{
  const int n = 100;
  bool result1 = true, result2 = true;

  for(int i=0; i<n; i++ ){
    zMat2D m( zRandF(-10,10), zRandF(-10,10), zRandF(-10,10), zRandF(-10,10) );
    zMat2D m_org = m, mt1, mt2;
    zMat2D m_ans( m.c.xx, m.c.xy, m.c.yx, m.c.yy ); /* rows of the transpose are columns of m */
    mt1 = m.transpose();
    m.transpose( mt2 );
    if( !mt1.isEqual( m_ans ) || !mt2.isEqual( m_ans ) ) result1 = false;
    if( !m.isEqual( m_org ) ) result2 = false;
  }
  zAssert( C++::zMat2D (transpose), result1 );
  zAssert( C++::zMat2D (transpose, original matrix unchanged), result2 );
}

void assert_mat2d_inv()
{
  const int n = 100;
  bool result1 = true, result2 = true, result3 = true;

  for(int i=0; i<n; i++ ){
    zMat2D m, m_org, m_inv;
    do{
      m = zMat2D( zRandF(-10,10), zRandF(-10,10), zRandF(-10,10), zRandF(-10,10) );
    } while( fabs( m.det() ) < 1.0 );
    m_org = m;
    zMat2D &ret = m.inv( m_inv );
    if( !( m * m_inv - zMat2D::zmat2Dident ).isTol( zTOL ) ||
        !( m_inv * m - zMat2D::zmat2Dident ).isTol( zTOL ) ) result1 = false;
    if( &ret != &m_inv || !m.isEqual( m_org ) ) result2 = false;
    m.inv( m );
    if( !( m - m_inv ).isTol( zTOL ) ) result3 = false;
  }
  zAssert( C++::zMat2D (inv), result1 );
  zAssert( C++::zMat2D (inv, original matrix unchanged), result2 );
  zAssert( C++::zMat2D (inv, overwrite), result3 );
}

int main()
{
  zRandInit();
  assert_mat2d_transpose();
  assert_mat2d_inv();
  return 0;
}

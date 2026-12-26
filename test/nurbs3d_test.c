#include <zeo/zeo_shape3d.h>

#define TEST_FILE "nurbs3d_test.ztk"

/* create a NURBS surface or curve with random control points and weights */
void create_rand(zNURBS3D *nurbs, int size1, int size2, int order1, int order2)
{
  int i, j;

  zNURBS3DAlloc( nurbs, size1, size2, order1, order2 );
  for( i=0; i<size1; i++ )
    for( j=0; j<size2; j++ ){
      zVec3DCreate( zNURBS3DCP(nurbs,i,j), i+zRandF(-0.3,0.3), j+zRandF(-0.3,0.3), zRandF(-1,1) );
      zNURBS3DSetWeight( nurbs, i, j, zRandF(0.5,2) );
    }
  /* non-uniform knots */
  for( i=order1+1; i<size1; i++ ) zNURBS3DSetKnot( nurbs, 0, i, zNURBS3DKnot(nurbs,0,i) + zRandF(-0.3,0.3) );
  for( i=order2+1; i<size2; i++ ) zNURBS3DSetKnot( nurbs, 1, i, zNURBS3DKnot(nurbs,1,i) + zRandF(-0.3,0.3) );
}

double rand_param(const zNURBS3D *nurbs, int i)
{
  return zRandF( zNURBS3DKnotS(nurbs,i), zNURBS3DKnotE(nurbs,i) );
}

bool nurbs_equal(const zNURBS3D *n1, const zNURBS3D *n2, double tol)
{
  int i, j;

  for( i=0; i<2; i++ ){
    if( zNURBS3DOrder(n1,i) != zNURBS3DOrder(n2,i) || zNURBS3DSlice(n1,i) != zNURBS3DSlice(n2,i) ||
        zNURBS3DCPNum(n1,i) != zNURBS3DCPNum(n2,i) || zNURBS3DKnotNum(n1,i) != zNURBS3DKnotNum(n2,i) ) return false;
    for( j=0; j<zNURBS3DKnotNum(n1,i); j++ )
      if( !zEqual( zNURBS3DKnot(n1,i,j), zNURBS3DKnot(n2,i,j), tol ) ) return false;
  }
  for( i=0; i<zNURBS3DCPNum(n1,0); i++ )
    for( j=0; j<zNURBS3DCPNum(n1,1); j++ )
      if( !zEqual( zNURBS3DWeight(n1,i,j), zNURBS3DWeight(n2,i,j), tol ) ||
          zVec3DDist( zNURBS3DCP(n1,i,j), zNURBS3DCP(n2,i,j) ) > tol ) return false;
  return true;
}

void assert_alloc(void)
{
  zNURBS3D nurbs;
  bool result;

  result = zNURBS3DAlloc( &nurbs, 4, 5, 2, 3 ) && zNURBS3DCPNum(&nurbs,0) == 4 && zNURBS3DCPNum(&nurbs,1) == 5 &&
    zNURBS3DOrder(&nurbs,0) == 2 && zNURBS3DOrder(&nurbs,1) == 3 && zNURBS3DKnotNum(&nurbs,0) == 7 && zNURBS3DKnotNum(&nurbs,1) == 9;
  zNURBS3DDestroy( &nurbs );
  zEchoOff();
  memset( (void *)&nurbs, 0xff, sizeof(zNURBS3D) );
  if( zNURBS3DAlloc( &nurbs, 3, 5, 3, 3 ) ) result = false;
  zNURBS3DDestroy( &nurbs ); /* safe even if it fails to allocate */
  if( zNURBS3DAlloc( &nurbs, 3, 5, 2, -1 ) ) result = false;
  zEchoOn();
  zNURBS3DDestroy( &nurbs );
  zAssert( zNURBS3DAlloc, result );
}

/* derivatives compared with the finite differences */
void assert_tspace(void)
{
  const double h = 1.0e-6;
  zNURBS3D nurbs;
  zVec3D p, q, n, t[2], d1, d2;
  double u, v;
  int i, k;
  bool result = true;

  for( i=0; i<100; i++ ){
    create_rand( &nurbs, 5, 6, 2, 3 );
    u = zLimit( rand_param( &nurbs, 0 ), 2*h, zNURBS3DKnotE(&nurbs,0)-2*h );
    v = zLimit( rand_param( &nurbs, 1 ), 2*h, zNURBS3DKnotE(&nurbs,1)-2*h );
    zNURBS3DVecTSpace( &nurbs, u, v, &p, &n, &t[0], &t[1] );
    if( zVec3DDist( zNURBS3DVec( &nurbs, u, v, &q ), &p ) > zTOL ) result = false;
    for( k=0; k<2; k++ ){
      zNURBS3DVec( &nurbs, k == 0 ? u-h : u, k == 1 ? v-h : v, &d1 );
      zNURBS3DVec( &nurbs, k == 0 ? u+h : u, k == 1 ? v+h : v, &d2 );
      zVec3DSubDRC( &d2, &d1 );
      zVec3DNormalizeDRC( &d2, 0 );
      if( zVec3DDist( &d2, &t[k] ) > 1.0e-4 || fabs( zVec3DInnerProd( &n, &t[k] ) ) > 1.0e-9 ) result = false;
    }
    zNURBS3DDestroy( &nurbs );
  }
  zAssert( zNURBS3DVec + zNURBS3DVecTSpace, result );
}

void assert_clone_xform(void)
{
  zNURBS3D src, dest, other;
  zFrame3D f;
  zVec3D p, q, r;
  double u, v;
  int i, curve;
  bool result_clone = true, result_xform = true, result_mismatch;

  zFrame3DFromPosZYX( &f, 1, 2, 3, 0.4, 0.5, 0.6 );
  for( curve=0; curve<2; curve++ ){
    if( curve ) create_rand( &src, 1, 6, 0, 3 ); else create_rand( &src, 5, 6, 2, 3 );
    zNURBS3DSetSlice( &src, 7, 8 );
    if( zNURBS3DClone( &src, &dest ) != &dest || !nurbs_equal( &src, &dest, 0 ) ) result_clone = false;
    for( i=0; i<100; i++ ){
      u = rand_param( &src, 0 );
      v = rand_param( &src, 1 );
      zNURBS3DVec( &src, u, v, &p );
      if( zNURBS3DXform( &src, &f, &dest ) != &dest ) result_xform = false;
      zNURBS3DVec( &dest, u, v, &q );
      if( zVec3DDist( zXform3D( &f, &p, &r ), &q ) > zTOL ) result_xform = false;
      if( zNURBS3DXformInv( &dest, &f, &dest ) != &dest ) result_xform = false; /* in place */
      zNURBS3DVec( &dest, u, v, &q );
      if( zVec3DDist( &p, &q ) > zTOL ) result_xform = false;
    }
    zNURBS3DDestroy( &src );
    zNURBS3DDestroy( &dest );
  }
  create_rand( &src, 5, 6, 2, 3 );
  create_rand( &other, 5, 7, 2, 3 );
  zEchoOff();
  result_mismatch = !zNURBS3DCopy( &src, &other ) && !zNURBS3DXform( &src, &f, &other );
  zEchoOn();
  zNURBS3DDestroy( &src );
  zNURBS3DDestroy( &other );
  zAssert( zNURBS3DClone, result_clone );
  zAssert( zNURBS3DXform + zNURBS3DXformInv, result_xform );
  zAssert( zNURBS3DCopy + zNURBS3DXform (size mismatch), result_mismatch );
}

void assert_mirror(void)
{
  zNURBS3D src, dest;
  zVec3D p, q, n, m;
  double u, v;
  int axis, i, curve;
  bool result = true;

  for( curve=0; curve<2; curve++ )
    for( axis=zX; axis<=zZ; axis++ ){
      if( curve ) create_rand( &src, 1, 6, 0, 3 ); else create_rand( &src, 5, 6, 2, 3 );
      if( zNURBS3DMirror( &src, &dest, (zAxis)axis ) != &dest ) result = false;
      for( i=0; i<100; i++ ){
        u = rand_param( &src, 0 );
        v = rand_param( &src, 1 );
        zNURBS3DVecNorm( &src, u, v, &p, &n );
        zNURBS3DVecNorm( &dest, zNURBS3DKnotS(&src,0)+zNURBS3DKnotE(&src,0)-u, v, &q, &m );
        p.e[axis] *= -1;
        n.e[axis] *= -1;
        if( zVec3DDist( &p, &q ) > zTOL || zVec3DDist( &n, &m ) > 1.0e-9 ) result = false;
      }
      zNURBS3DDestroy( &src );
      zNURBS3DDestroy( &dest );
    }
  zEchoOff();
  create_rand( &src, 5, 6, 2, 3 );
  if( zNURBS3DMirror( &src, &dest, zXA ) ) result = false;
  zEchoOn();
  zNURBS3DDestroy( &src );
  zAssert( zNURBS3DMirror, result );
}

/* closed surfaces and those mirrored: the inside is kept, and polyhedra have positive volumes */
void assert_closed(void)
{
  zNURBS3D nurbs[2];
  zShape3D shape, mirror;
  zSphere3D sphere;
  zBox3D box;
  zCone3D cone;
  zECyl3D ecyl;
  zPH3D ph;
  zVec3D c1, c2, p, q;
  double vol = 0, volph, d;
  int i, j, k;
  bool result_dist = true, result_ph = true, result_shape = true;

  zVec3DCreate( &c1, 0.1, 0.2, 0.3 );
  zVec3DCreate( &c2, 0.3, 0.1, 2.3 );
  for( k=0; k<5; k++ ){
    switch( k ){
    case 0: zSphere3DCreate( &sphere, &c1, 1, 0 ); zSphere3DToNURBS( &sphere, &nurbs[0] ); vol = zSphere3DVolume( &sphere ); break;
    case 1: zBox3DCreateAlign( &box, &c1, 1, 2, 3 ); zBox3DToNURBS( &box, &nurbs[0] ); vol = zBox3DVolume( &box ); break;
    case 2: zCone3DCreate( &cone, &c1, &c2, 1, 0 ); zCone3DToNURBS( &cone, &nurbs[0] ); vol = zCone3DVolume( &cone ); break;
    case 3: zECyl3DCreate( &ecyl, &c1, &c2, 1, 2, ZVEC3DX, 0 ); zECyl3DToNURBS( &ecyl, &nurbs[0] ); vol = zECyl3DVolume( &ecyl ); break;
    case 4: zNURBS3DCreateTorus( &nurbs[0], &c1, ZVEC3DX, ZVEC3DY, ZVEC3DZ, 2, 0.5 ); vol = 2*zPI*zPI*2*0.25; break;
    }
    zNURBS3DMirror( &nurbs[0], &nurbs[1], zX );
    for( i=0; i<20; i++ ){
      zVec3DCreate( &p, zRandF(-3,3), zRandF(-3,3), zRandF(-3,3) );
      zVec3DCopy( &p, &q );
      q.e[zX] *= -1;
      d = zNURBS3DSignedDistFromPoint( &nurbs[0], &p );
      if( fabs( d - zNURBS3DSignedDistFromPoint( &nurbs[1], &q ) ) > 1.0e-9 ) result_dist = false;
    }
    for( j=0; j<2; j++ ){
      zNURBS3DSetSlice( &nurbs[j], 120, 60 );
      if( zNURBS3DToPH( &nurbs[j], &ph ) != &ph ) result_ph = false;
      volph = zPH3DVolume( &ph );
      if( fabs( volph - vol ) > 0.01 * vol ){
        eprintf( "%d %d: volume %g / %g\n", k, j, volph, vol );
        result_ph = false;
      }
      zPH3DDestroy( &ph );
    }
    zShape3DInit( &shape );
    zShape3DInit( &mirror );
    shape.com = &zeo_shape3d_nurbs_com;
    shape.body = &nurbs[0];
    zNameSet( &shape, "nurbs" );
    if( zShape3DMirror( &shape, &mirror, zX ) != &mirror || !nurbs_equal( zShape3DNURBS(&mirror), &nurbs[1], 0 ) ) result_shape = false;
    zShape3DDestroy( &mirror );
    zNameFree( &shape );
    zShape3DInit( &shape );
    for( j=0; j<2; j++ ) zNURBS3DDestroy( &nurbs[j] );
  }
  zAssert( zNURBS3DSignedDistFromPoint (mirrored surface), result_dist );
  zAssert( zNURBS3DToPH, result_ph );
  zAssert( zShape3DMirror (NURBS), result_shape );
}

/* Euler characteristic of a polyhedron, or -1 if there is an edge that is not shared by two faces in
 * the opposite directions */
int euler(const zPH3D *ph)
{
  int i, j, k, l, v1, v2, count;

  for( i=0; i<zPH3DFaceNum(ph); i++ )
    for( j=0; j<3; j++ ){
      v1 = zPH3DFaceVert(ph,i,j) - zPH3DVertBuf(ph);
      v2 = zPH3DFaceVert(ph,i,(j+1)%3) - zPH3DVertBuf(ph);
      for( count=0, k=0; k<zPH3DFaceNum(ph); k++ )
        for( l=0; l<3; l++ )
          if( zPH3DFaceVert(ph,k,l) == zPH3DVert(ph,v2) && zPH3DFaceVert(ph,k,(l+1)%3) == zPH3DVert(ph,v1) ) count++;
      if( count != 1 ) return -1;
    }
  return zPH3DVertNum(ph) - zPH3DFaceNum(ph) / 2;
}

/* poles and seams are merged independently of the scale and the location */
void assert_to_ph_merge(void)
{
  const double scale[] = { 1.0e-6, 1, 1.0e6 };
  zNURBS3D nurbs;
  zSphere3D sphere;
  zPH3D ph;
  zVec3D c;
  int i;
  bool result = true;

  for( i=0; i<3; i++ ){
    zVec3DCreate( &c, 0.1*scale[i], 0.2*scale[i], -0.3*scale[i] );
    zSphere3DCreate( &sphere, &c, scale[i], 0 );
    zSphere3DToNURBS( &sphere, &nurbs );
    zNURBS3DSetSlice( &nurbs, 12, 8 );
    zNURBS3DToPH( &nurbs, &ph );
    if( zPH3DVertNum(&ph) != 12*7+2 || zPH3DFaceNum(&ph) != 12*7*2 || euler( &ph ) != 2 ) result = false;
    zPH3DDestroy( &ph );
    zNURBS3DDestroy( &nurbs );
    zNURBS3DCreateTorus( &nurbs, &c, ZVEC3DX, ZVEC3DY, ZVEC3DZ, 2*scale[i], 0.5*scale[i] );
    zNURBS3DSetSlice( &nurbs, 12, 8 );
    zNURBS3DToPH( &nurbs, &ph );
    if( zPH3DVertNum(&ph) != 12*8 || zPH3DFaceNum(&ph) != 12*8*2 || euler( &ph ) != 0 ) result = false;
    zPH3DDestroy( &ph );
    zNURBS3DDestroy( &nurbs );
  }
  /* a curve */
  create_rand( &nurbs, 1, 6, 0, 3 );
  if( !zNURBS3DToPH( &nurbs, &ph ) || zPH3DVertNum(&ph) != zNURBS3DSlice(&nurbs,1) + 1 || zPH3DFaceNum(&ph) != 0 ) result = false;
  zPH3DDestroy( &ph );
  zNURBS3DDestroy( &nurbs );
  zAssert( zNURBS3DToPH (merge of vertices), result );
}

bool read_nurbs(zNURBS3D *nurbs)
{
  ZTK ztk;
  bool ret;

  ZTKInit( &ztk );
  if( !ZTKParse( &ztk, TEST_FILE ) ) return false;
  ZTKTagRewind( &ztk );
  ret = zNURBS3DFromZTK( nurbs, &ztk ) == nurbs;
  ZTKDestroy( &ztk );
  return ret;
}

bool read_str(zNURBS3D *nurbs, const char *str)
{
  FILE *fp;

  if( !( fp = fopen( TEST_FILE, "w" ) ) ) return false;
  fprintf( fp, "[nurbs]\n%s", str );
  fclose( fp );
  return read_nurbs( nurbs );
}

void assert_ztk(void)
{
  const char *invalid[] = {
    "slice: 3 3\n", /* neither knots nor control points */
    "uknot: 4 ( 0 0 1 1 )\nsize: 2 2\ncp: 0 0 1 ( 0 0 0 )\n", /* no knots in an axis */
    "uknot: 4 ( 0 0 1 1 )\nvknot: 4 ( 0 0 1 1 )\n", /* no control points */
    "uknot: 4 ( 0 0 1 1 )\nvknot: 3 ( 0 1 2 )\nsize: 2 2\n", /* few knots */
    "uknot: 4 ( 0 0 1 1 )\nvknot: 5 ( 0 0 1 1 1 )\nsize: 2 2\n", /* too many knots */
    "uknot: 4 ( 0 0 1 1 )\nvknot: 4 ( 0 0 1 1 )\nsize: 2 2\ncp: 2 0 1 ( 0 0 0 )\n", /* invalid index */
  };
  zNURBS3D src, dest;
  zPH3D ph;
  FILE *fp;
  int i;
  bool result = true, result_invalid = true, result_slice;

  for( i=0; i<2; i++ ){
    if( i == 0 ) create_rand( &src, 5, 6, 2, 3 ); else create_rand( &src, 1, 6, 0, 3 );
    zNURBS3DSetSlice( &src, 7, 8 );
    fp = fopen( TEST_FILE, "w" );
    fprintf( fp, "[nurbs]\n" );
    zNURBS3DFPrintZTK( fp, &src );
    fclose( fp );
    if( !read_nurbs( &dest ) || !nurbs_equal( &src, &dest, 1.0e-9 ) ) result = false;
    zNURBS3DDestroy( &src );
    zNURBS3DDestroy( &dest );
  }
  zEchoOff();
  for( i=0; i<(int)(sizeof(invalid)/sizeof(invalid[0])); i++ ){
    if( read_str( &dest, invalid[i] ) || zNURBS3DCPNum(&dest,0) != 0 || dest.param[0].knot || dest.param[1].knot ){
      eprintf( "case %d\n", i );
      result_invalid = false;
    }
    zNURBS3DDestroy( &dest );
  }
  zEchoOn();
  result_slice = read_str( &dest, "uknot: 4 ( 0 0 1 1 )\nvknot: 4 ( 0 0 1 1 )\nsize: 2 2\n"
    "cp: 0 0 1 ( 0 0 0 )\ncp: 0 1 1 ( 0 1 0 )\ncp: 1 0 1 ( 1 0 0 )\ncp: 1 1 1 ( 1 1 0 )\n" ) &&
    zNURBS3DSlice(&dest,0) == ZM_BSPLINE_DEFAULT_SLICE && zNURBS3DSlice(&dest,1) == ZM_BSPLINE_DEFAULT_SLICE &&
    zNURBS3DToPH( &dest, &ph ) && zPH3DFaceNum(&ph) == 2*ZM_BSPLINE_DEFAULT_SLICE*ZM_BSPLINE_DEFAULT_SLICE;
  zPH3DDestroy( &ph );
  zNURBS3DDestroy( &dest );
  remove( TEST_FILE );
  zAssert( zNURBS3DFPrintZTK + zNURBS3DFromZTK, result );
  zAssert( zNURBS3DFromZTK (invalid data), result_invalid );
  zAssert( zNURBS3DFromZTK (default slices), result_slice );
}

void assert_empty(void)
{
  zNURBS3D nurbs, dest;
  zPH3D ph;
  zVec3D p, cp;
  FILE *fp;
  bool result;

  zNURBS3DInit( &nurbs );
  zVec3DZero( &p );
  zEchoOff();
  result = !zNURBS3DVec( &nurbs, 0, 0, &cp ) && !zNURBS3DVecNorm( &nurbs, 0, 0, &cp, &p ) &&
    zNURBS3DClosest( &nurbs, &p, &cp, NULL, NULL ) == HUGE_VAL && zNURBS3DDistFromPoint( &nurbs, &p ) == HUGE_VAL &&
    zNURBS3DSignedDistFromPoint( &nurbs, &p ) == HUGE_VAL && !zNURBS3DPointIsInside( &nurbs, &p, 0 ) &&
    !zNURBS3DToPH( &nurbs, &ph ) && !zNURBS3DClone( &nurbs, &dest ) && !zNURBS3DMirror( &nurbs, &dest, zX );
  zNURBS3DAlloc( &nurbs, 3, 3, 2, 2 );
  zNURBS3DSetWeight( &nurbs, 0, 0, 0 );
  if( zNURBS3DToPH( &nurbs, &ph ) ) result = false; /* a point is not defined due to a zero weight */
  zEchoOn();
  zPH3DDestroy( &ph );
  zNURBS3DDestroy( &nurbs );
  if( ( fp = fopen( TEST_FILE, "w" ) ) ){
    zNURBS3DFPrintZTK( fp, &nurbs );
    fclose( fp );
    remove( TEST_FILE );
  }
  zAssert( zNURBS3D (empty), result );
}

int main(void)
{
  zRandInit();
  assert_alloc();
  assert_tspace();
  assert_clone_xform();
  assert_mirror();
  assert_closed();
  assert_to_ph_merge();
  assert_ztk();
  assert_empty();
  return 0;
}

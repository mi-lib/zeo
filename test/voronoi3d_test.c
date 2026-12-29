#include <zeo/zeo.h>

/* point sets for the tests */
enum{ DATA_RAND, DATA_GRID, DATA_GRID_ROTATED, DATA_INTEGER, DATA_SPHERE, DATA_DUPLICATE, DATA_THIN, DATA_PYRAMID, DATA_TYPE_NUM };

#define NG 4
#define N  ( NG*NG*NG )

/* generate a set of points. */
void data_gen(zVec3DData *data, int type)
{
  zVec3D v;
  zMat3D r;
  int i, j;

  zMat3DFromZYX( &r, zRandF(-zPI,zPI), zRandF(-zPI,zPI), zRandF(-zPI,zPI) );
  zVec3DDataInitArray( data, N );
  for( i=0; i<N; i++ ){
    j = type == DATA_DUPLICATE ? zRandI( 0, N-1 ) : i;
    zVec3DCreate( &v, j / (NG*NG), j / NG % NG, j % NG );
    switch( type ){
    case DATA_RAND:    zVec3DCreate( &v, zRandF(-10,10), zRandF(-10,10), zRandF(-10,10) ); break;
    case DATA_GRID_ROTATED: zMulMat3DVec3DDRC( &r, &v ); break;
    case DATA_INTEGER: zVec3DCreate( &v, zRandI(-2,2), zRandI(-2,2), zRandI(-2,2) ); break;
    case DATA_SPHERE:  zVec3DCreatePolar( &v, 1, acos( zRandF(-1,1) ), zRandF(-zPI,zPI) ); break;
    case DATA_THIN:    zVec3DCreate( &v, zRandF(-10,10), zRandF(-10,10), zRandF(-1e-6,1e-6) ); break;
    case DATA_PYRAMID: /* all but the last point are on a plane */
      if( i < N-1 ) zVec3DCreate( &v, i / NG, i % NG, 0 ); else zVec3DCreate( &v, 1, 1, 1 );
      break;
    default: ;
    }
    zVec3DDataAdd( data, &v );
  }
}

/* the j-th vertex of the i-th face of a tetrahedron, which directs outward */
zVec3D *face_vert(const zDelaunayTetra3D *t, int i, int j)
{
  const int id[4][3] = { { 1, 2, 3 }, { 0, 3, 2 }, { 0, 1, 3 }, { 0, 2, 1 } };
  return zTetra3DVert( &t->t, id[i][j] );
}

/* check if two tetrahedra share a face as the i-th face of t and the j-th one of a. */
bool check_share_face(const zDelaunayTetra3D *t, int i, const zDelaunayTetra3D *a, int j)
{
  int k;

  for( k=0; k<3; k++ )
    if( face_vert(t,i,0) == face_vert(a,j,k) )
      return face_vert(t,i,1) == face_vert(a,j,(k+2)%3) && face_vert(t,i,2) == face_vert(a,j,(k+1)%3);
  return false;
}

/* check orientation, adjacency, emptiness of circumspheres, and the volume of tetrahedra. */
bool check_delaunay(zVec3DData *data, zDelaunayTetra3DList *tl)
{
  zDelaunayTetra3DListCell *tc;
  zDelaunayTetra3D *t, *a;
  zPH3D ch;
  zVec3D *v;
  double vol = 0, vol_ch;
  int i, j;
  bool is_vert, result = true;

  zListForEach( tl, tc ){
    t = &tc->data;
    if( zVec3DOrient3D( zTetra3DVert(&t->t,0), zTetra3DVert(&t->t,1), zTetra3DVert(&t->t,2), zTetra3DVert(&t->t,3) ) <= 0 ) result = false;
    vol += zTetra3DVolume( &t->t );
    zVec3DDataRewind( data );
    while( ( v = zVec3DDataFetch( data ) ) )
      if( zVec3DInSphere3D( zTetra3DVert(&t->t,0), zTetra3DVert(&t->t,1), zTetra3DVert(&t->t,2), zTetra3DVert(&t->t,3), v ) > 0 ) result = false;
    for( i=0; i<4; i++ ){
      if( !( a = t->adj[i] ) ){ /* on the convex hull */
        zVec3DDataRewind( data );
        while( ( v = zVec3DDataFetch( data ) ) )
          if( zVec3DOrient3D( face_vert(t,i,0), face_vert(t,i,1), face_vert(t,i,2), v ) > 0 ) result = false;
        continue;
      }
      for( j=0; j<4 && a->adj[j]!=t; j++ );
      if( j == 4 || !check_share_face( t, i, a, j ) ) result = false;
    }
  }
  /* all points are vertices */
  zVec3DDataRewind( data );
  while( ( v = zVec3DDataFetch( data ) ) ){
    is_vert = false;
    zListForEach( tl, tc )
      for( i=0; i<4; i++ )
        if( zVec3DMatch( zTetra3DVert(&tc->data.t,i), v ) ) is_vert = true;
    if( !is_vert ) result = false;
  }
  zVec3DDataConvexHull( data, &ch );
  vol_ch = zPH3DVolume( &ch );
  zPH3DDestroy( &ch );
  return result && zIsTol( vol - vol_ch, 1e-8 * vol_ch );
}

void assert_delaunay3d(void)
{
  zVec3DData data;
  zDelaunayTetra3DList tl;
  int i, type;
  bool result[DATA_TYPE_NUM];

  for( type=0; type<DATA_TYPE_NUM; type++ ){
    result[type] = true;
    for( i=0; i<20; i++ ){
      data_gen( &data, type );
      if( !zVec3DDataDelaunayTetrahedralize( &data, &tl ) || !check_delaunay( &data, &tl ) ) result[type] = false;
      zDelaunayTetra3DListDestroy( &tl );
      zVec3DDataDestroy( &data );
    }
  }
  zAssert( zVec3DDataDelaunayTetrahedralize, result[DATA_RAND] );
  zAssert( zVec3DDataDelaunayTetrahedralize (grid), result[DATA_GRID] );
  zAssert( zVec3DDataDelaunayTetrahedralize (rotated grid), result[DATA_GRID_ROTATED] );
  zAssert( zVec3DDataDelaunayTetrahedralize (integer coordinates), result[DATA_INTEGER] );
  zAssert( zVec3DDataDelaunayTetrahedralize (points on a sphere), result[DATA_SPHERE] );
  zAssert( zVec3DDataDelaunayTetrahedralize (duplicate points), result[DATA_DUPLICATE] );
  zAssert( zVec3DDataDelaunayTetrahedralize (thin set), result[DATA_THIN] );
  zAssert( zVec3DDataDelaunayTetrahedralize (pyramid), result[DATA_PYRAMID] );
}

/* four points form only a tetrahedron. */
void assert_delaunay3d_tetra(void)
{
  zVec3D v[4];
  zVec3DData data;
  zDelaunayTetra3DList tl;
  zDelaunayTetra3D *t;
  int i;
  bool result = true;

  for( i=0; i<4; i++ )
    zVec3DCreate( &v[i], zRandF(-10,10), zRandF(-10,10), zRandF(-10,10) );
  zVec3DDataAssignArrayDirect( &data, v, 4 );
  if( !zVec3DDataDelaunayTetrahedralize( &data, &tl ) || zListSize(&tl) != 1 || !check_delaunay( &data, &tl ) ) result = false;
  t = &zListHead(&tl)->data;
  for( i=0; i<4; i++ )
    if( t->adj[i] || zTetra3DContigVert( &t->t, &v[i], NULL ) != &v[i] ) result = false; /* the original points are referred to */
  zDelaunayTetra3DListDestroy( &tl );
  zVec3DDataDestroy( &data );
  zAssert( zVec3DDataDelaunayTetrahedralize (four points), result );
}

/* vertices of the Schoenhardt polyhedron, which cannot be tetrahedralized without additional vertices. The
 * tetrahedralization of the set of the vertices fills the convex hull instead, so that at least one of the
 * concave edges, which connect the i-th and the ( ( i + 1 ) % 3 + 3 )-th vertices, does not appear. */
void assert_schoenhardt(void)
{
  zVec3D v[6];
  zVec3DData data;
  zDelaunayTetra3DList tl;
  zDelaunayTetra3DListCell *tc;
  int i, n;
  bool is_edge[3], result = true;

  for( i=0; i<3; i++ ){
    zVec3DCreate( &v[i],   cos(zPIx2*i/3), sin(zPIx2*i/3), 0 );
    zVec3DCreate( &v[i+3], cos(zPIx2*i/3+zPI/6), sin(zPIx2*i/3+zPI/6), 1 );
    is_edge[i] = false;
  }
  zVec3DDataAssignArrayDirect( &data, v, 6 );
  if( !zVec3DDataDelaunayTetrahedralize( &data, &tl ) || !check_delaunay( &data, &tl ) ) result = false;
  zListForEach( &tl, tc )
    for( i=0; i<3; i++ )
      if( zVec3DMatch( zTetra3DContigVert( &tc->data.t, &v[i], NULL ), &v[i] ) &&
          zVec3DMatch( zTetra3DContigVert( &tc->data.t, &v[(i+1)%3+3], NULL ), &v[(i+1)%3+3] ) ) is_edge[i] = true;
  for( n=0, i=0; i<3; i++ )
    if( is_edge[i] ) n++;
  if( n == 3 ) result = false;
  zDelaunayTetra3DListDestroy( &tl );
  zVec3DDataDestroy( &data );
  zAssert( zVec3DDataDelaunayTetrahedralize (Schoenhardt polyhedron), result );
}

/* tetrahedralization does not exist for coplanar, collinear or coincident points. */
void assert_coplanar(void)
{
  zVec3DData data;
  zDelaunayTetra3DList tl;
  zVoronoi3DList vl;
  zVec3D v;
  int i, k;
  bool result = true, result_voronoi = true;

  zEchoOff();
  for( k=0; k<4; k++ ){ /* empty, coincident, collinear and coplanar */
    zVec3DDataInitArray( &data, N );
    for( i=0; k>0 && i<N; i++ ){
      zVec3DCreate( &v, k>1 ? i : 1, k>2 ? i*i : 1, 0 );
      v.c.z = 2 * v.c.x - 3 * v.c.y;
      zVec3DDataAdd( &data, &v );
    }
    if( zVec3DDataDelaunayTetrahedralize( &data, &tl ) || !zListIsEmpty( &tl ) ) result = false;
    if( zVec3DDataVoronoiDiagram( &data, &vl ) || !zListIsEmpty( &vl ) ) result_voronoi = false;
    zVec3DDataDestroy( &data );
  }
  zEchoOn();
  zAssert( zVec3DDataDelaunayTetrahedralize (coplanar points), result );
  zAssert( zVec3DDataVoronoiDiagram (coplanar points), result_voronoi );
}

/* check if cells of a 3D Voronoi diagram are closed and convex, have their own seeds inside, and fill the box. */
bool check_voronoi(zVec3DData *data, zVoronoi3DList *vl)
{
  zVoronoi3DCell *vc;
  zAABox3D box;
  zPH3D *ph;
  zVec3D *v;
  double vol = 0, margin, d, tol;
  int i, num = 0;
  bool result = true;

  zVec3DDataAABB( data, &box, NULL );
  margin = 0.5 * zVec3DDist( &box.min, &box.max );
  for( i=0; i<3; i++ ){
    box.min.e[i] -= margin;
    box.max.e[i] += margin;
  }
  tol = 1e-9 * zVec3DDist( &box.min, &box.max );
  zListForEach( vl, vc ){
    ph = &vc->data.cell;
    if( !zPH3DIsClosed( ph ) || !zPH3DIsConvex( ph ) || !zPH3DPointIsInside( ph, vc->data.seed, tol ) ) result = false;
    vol += zPH3DVolume( ph );
    /* the seed is the closest point to all vertices */
    for( i=0; i<zPH3DVertNum(ph); i++ ){
      d = zVec3DDist( zPH3DVert(ph,i), vc->data.seed );
      zVec3DDataRewind( data );
      while( ( v = zVec3DDataFetch( data ) ) )
        if( zVec3DDist( zPH3DVert(ph,i), v ) < d - tol ) result = false;
    }
  }
  /* all distinct points have cells */
  zVec3DDataRewind( data );
  while( ( v = zVec3DDataFetch( data ) ) ){
    zListForEach( vl, vc )
      if( vc->data.seed == v ) break;
    if( vc != zListRoot(vl) ){
      num++;
      continue;
    }
    zListForEach( vl, vc )
      if( zVec3DMatch( vc->data.seed, v ) ) break;
    if( vc == zListRoot(vl) ) result = false;
  }
  return result && num == zListSize(vl) && zIsTol( vol / zAABox3DVolume( &box ) - 1, 1e-9 );
}

void assert_voronoi3d(void)
{
  zVec3DData data;
  zVoronoi3DList vl;
  int i, type;
  bool result[DATA_TYPE_NUM];

  for( type=0; type<DATA_TYPE_NUM; type++ ){
    result[type] = true;
    for( i=0; i<20; i++ ){
      data_gen( &data, type );
      if( !zVec3DDataVoronoiDiagram( &data, &vl ) || !check_voronoi( &data, &vl ) ) result[type] = false;
      zVoronoi3DListDestroy( &vl );
      zVec3DDataDestroy( &data );
    }
  }
  zAssert( zVec3DDataVoronoiDiagram, result[DATA_RAND] );
  zAssert( zVec3DDataVoronoiDiagram (grid), result[DATA_GRID] );
  zAssert( zVec3DDataVoronoiDiagram (rotated grid), result[DATA_GRID_ROTATED] );
  zAssert( zVec3DDataVoronoiDiagram (integer coordinates), result[DATA_INTEGER] );
  zAssert( zVec3DDataVoronoiDiagram (points on a sphere), result[DATA_SPHERE] );
  zAssert( zVec3DDataVoronoiDiagram (duplicate points), result[DATA_DUPLICATE] );
  zAssert( zVec3DDataVoronoiDiagram (thin set), result[DATA_THIN] );
  zAssert( zVec3DDataVoronoiDiagram (pyramid), result[DATA_PYRAMID] );
}

/* points perturbed by noises comparable with the tolerance, and points closer to each other than it */
void assert_voronoi3d_noise(void)
{
  zVec3DData data;
  zVoronoi3DList vl;
  zVoronoi3DCell *vc;
  zAABox3D box;
  zVec3D v[N], p;
  double vol, noise, margin;
  int i, j, k;
  bool result = true;

  for( k=0; k<100; k++ ){
    noise = pow( 10, zRandF(-15,-10) );
    for( i=0; i<N; i++ ){
      if( k % 2 && i >= N/2 ) zVec3DCopy( &v[i-N/2], &v[i] );
      else zVec3DCreatePolar( &v[i], 1, acos( zRandF(-1,1) ), zRandF(-zPI,zPI) );
      zVec3DCreate( &p, zRandF(-noise,noise), zRandF(-noise,noise), zRandF(-noise,noise) );
      zVec3DAddDRC( &v[i], &p );
    }
    zVec3DDataAssignArrayDirect( &data, v, N );
    if( !zVec3DDataVoronoiDiagram( &data, &vl ) ) result = false;
    vol = 0;
    zListForEach( &vl, vc ){
      if( !zPH3DIsClosed( &vc->data.cell ) ) result = false;
      vol += zPH3DVolume( &vc->data.cell );
    }
    zVec3DDataAABB( &data, &box, NULL );
    margin = 0.5 * zVec3DDist( &box.min, &box.max );
    for( j=0; j<3; j++ ){
      box.min.e[j] -= margin;
      box.max.e[j] += margin;
    }
    if( !zIsTol( vol / zAABox3DVolume( &box ) - 1, 1e-9 ) ) result = false;
    zVoronoi3DListDestroy( &vl );
    zVec3DDataDestroy( &data );
  }
  zAssert( zVec3DDataVoronoiDiagram (perturbed points), result );
}

int main(int argc, char *argv[])
{
  zRandInit();
  assert_delaunay3d();
  assert_delaunay3d_tetra();
  assert_schoenhardt();
  assert_voronoi3d();
  assert_voronoi3d_noise();
  assert_coplanar();
  return 0;
}

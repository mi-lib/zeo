/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_elem3d_sphere - 3D sphere.
 */

#include <zeo/zeo_elem3d.h>

/* ********************************************************** */
/* 3D sphere class
 * ********************************************************** */

/* create a 3D sphere. */
zSphere3D *zSphere3DCreate(zSphere3D *sphere, const zVec3D *center, double radius, int div)
{
  zSphere3DSetCenter( sphere, center );
  zSphere3DSetRadius( sphere, radius );
  zSphere3DSetDiv( sphere, div == 0 ? ZEO_ELEM_DEFAULT_DIV : div );
  return sphere;
}

/* initialize a 3D sphere. */
zSphere3D *zSphere3DInit(zSphere3D *sphere)
{
  return zSphere3DCreate( sphere, ZVEC3DZERO, 0, 0 );
}

/* allocate memory for a 3D sphere. */
ZDEF_ALLOC_FUNCTION( zSphere3D )

/* copy a 3D sphere. */
zSphere3D *zSphere3DCopy(const zSphere3D *src, zSphere3D *dest)
{
  return zSphere3DCreate( dest,
    zSphere3DCenter(src), zSphere3DRadius(src), zSphere3DDiv(src) );
}

/* mirror a 3D sphere. */
zSphere3D *zSphere3DMirror(const zSphere3D *src, zSphere3D *dest, zAxis axis)
{
  zSphere3DCopy( src, dest );
  zSphere3DCenter(dest)->e[(int)axis] *= -1;
  return dest;
}

/* transform coordinates of a 3D sphere. */
zSphere3D *zSphere3DXform(const zSphere3D *src, const zFrame3D *frame, zSphere3D *dest)
{
  zXform3D( frame, zSphere3DCenter(src), zSphere3DCenter(dest) );
  zSphere3DSetRadius( dest, zSphere3DRadius(src) );
  zSphere3DSetDiv( dest, zSphere3DDiv(src) );
  return dest;
}

/* inversely transform coordinates of a 3D sphere. */
zSphere3D *zSphere3DXformInv(const zSphere3D *src, const zFrame3D *frame, zSphere3D *dest)
{
  zXform3DInv( frame, zSphere3DCenter(src), zSphere3DCenter(dest) );
  zSphere3DSetRadius( dest, zSphere3DRadius(src) );
  zSphere3DSetDiv( dest, zSphere3DDiv(src) );
  return dest;
}

/* closest point from a point to a sphere. */
double zSphere3DClosest(const zSphere3D *sphere, const zVec3D *point, zVec3D *closestpoint)
{
  double d;

  if( ( d = zSphere3DSignedClosest( sphere, point, closestpoint ) ) > 0 ) return d;
  zVec3DCopy( point, closestpoint );
  return 0;
}

/* signed closest point from a point to a sphere. */
double zSphere3DSignedClosest(const zSphere3D *sphere, const zVec3D *point, zVec3D *closestpoint)
{
  zVec3D d;
  double l;

  zVec3DSub( point, zSphere3DCenter(sphere), &d );
  if( ( l = zVec3DNorm( &d ) ) == 0 ) /* all points on the sphere are the closest */
    zVec3DCat( zSphere3DCenter(sphere), zSphere3DRadius(sphere), ZVEC3DX, closestpoint );
  else
    zVec3DCat( zSphere3DCenter(sphere), zSphere3DRadius(sphere)/l, &d, closestpoint );
  return l - zSphere3DRadius(sphere);
}

/* signed distance from a point to a 3D sphere. */
double zSphere3DSignedDistFromPoint(const zSphere3D *sphere, const zVec3D *point)
{
  return zVec3DDist( point, zSphere3DCenter(sphere) ) - zSphere3DRadius(sphere);
}

/* distance from a point to a 3D sphere. */
double zSphere3DDistFromPoint(const zSphere3D *sphere, const zVec3D *point)
{
  double d;

  return ( d = zSphere3DSignedDistFromPoint( sphere, point ) ) > 0 ? d : 0;
}

/* judge if a point is inside of a 3D sphere. */
bool zSphere3DPointIsInside(const zSphere3D *sphere, const zVec3D *point, double margin)
{
  return zSphere3DSignedDistFromPoint( sphere, point ) < margin;
}

/* create a 3D sphere from two points at both ends of diameter. */
zSphere3D *zSphere3DFrom2(zSphere3D *sphere, const zVec3D *v1, const zVec3D *v2)
{
  zVec3D c;
  double r;

  r = zVec3DDist( zVec3DMid( v1, v2, &c ), v1 );
  return zSphere3DCreate( sphere, &c, r, 0 );
}

/* create a 3D sphere from three points to include their circumcircle as the great circle. */
zSphere3D *zSphere3DFrom3(zSphere3D *sphere, const zVec3D *v1, const zVec3D *v2, const zVec3D *v3)
{
  zVec3D c;
  zTri3D t;
  double r;

  zTri3DCreate( &t, v1, v2, v3 );
  if( !zTri3DCircumcenter( &t, &c ) ) return NULL;
  r = zVec3DDist( &c, v3 );
  return zSphere3DCreate( sphere, &c, r, 0 );
}

/* create a 3D sphere from four points as the circumscribing sphere of them. */
zSphere3D *zSphere3DFrom4(zSphere3D *sphere, const zVec3D *v1, const zVec3D *v2, const zVec3D *v3, const zVec3D *v4)
{
  zTetra3D t;
  zVec3D c;

  zTetra3DCreate( &t, v1, v2, v3, v4 );
  if( !zTetra3DCircumcenter( &t, &c ) ) return NULL;
  return zSphere3DCreate( sphere, &c, zVec3DDist( &c, v1 ), 0 );
}

/* volume of a 3D sphere. */
double zSphere3DVolume(const zSphere3D *sphere)
{
  return 4.0 * zPI * pow(zSphere3DRadius(sphere),3) / 3.0;
}

/* inertia tensor about barycenter of a 3D sphere from mass. */
zMat3D *zSphere3DBaryInertiaMass(const zSphere3D *sphere, double mass, zMat3D *inertia)
{
  double i;

  i = 0.4 * mass * zSqr( zSphere3DRadius(sphere) );
  zMat3DCreate( inertia, i, 0, 0, 0, i, 0, 0, 0, i );
  return inertia;
}

/* inertia tensor about barycenter of a 3D sphere. */
zMat3D *zSphere3DBaryInertia(const zSphere3D *sphere, double density, zMat3D *inertia)
{
  return zSphere3DBaryInertiaMass( sphere, density * zSphere3DVolume( sphere ), inertia );
}

/* ********************************************************** */
/* list of 3D spheres
 * ********************************************************** */

/* add a 3D sphere to a list. */
zSphere3DListCell *zSphere3DListAdd(zSphere3DList *list, const zSphere3D *sphere)
{
  zSphere3DListCell *cell;

  if( !( cell = zAlloc( zSphere3DListCell, 1 ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  zSphere3DCopy( sphere, &cell->data );
  zListInsertHead( list, cell );
  return cell;
}

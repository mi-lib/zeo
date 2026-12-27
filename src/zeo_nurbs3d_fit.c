/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_nurbs3d_fit - fitting of NURBS curve / surface.
 */

#include <zeo/zeo_nurbs3d.h>

/* check if a NURBS is empty. */
static bool _zNURBS3DFitIsEmpty(const zNURBS3D *nurbs)
{
  if( nurbs->param[0].knot && nurbs->param[1].knot && zArray2Buf(&nurbs->cpnet) ) return false;
  ZRUNERROR( ZEO_ERR_NURBS_EMPTY );
  return true;
}

/* assign parameters along an axis to points on a grid based on the chord length summed up over the grid.
 * num and step are the number of points and the distance between adjacent points in the array along the
 * axis, and num_cross and step_cross are those across the axis. */
static void _zNURBS3DChordLengthParamAxis(const zNURBS3D *nurbs, zAxis axis, const zVec3DArray *point, int num, int step, int num_cross, int step_cross, zVec2DArray *param)
{
  int i, j, k;
  double s = 0, ts, te, t;

  ts = zNURBS3DKnotS(nurbs,axis);
  te = zNURBS3DKnotE(nurbs,axis);
  zArrayElemNC(param,0)->e[axis] = 0;
  for( i=1; i<num; i++ ){
    for( j=0; j<num_cross; j++ ){
      k = i * step + j * step_cross;
      s += zVec3DDist( zArrayElemNC(point,k-step), zArrayElemNC(point,k) );
    }
    zArrayElemNC(param,i*step)->e[axis] = s;
  }
  for( i=0; i<num; i++ ){
    if( i == 0 ) t = ts; else
    if( i == num - 1 ) t = te; else{
      t = s == 0 ? (double)i / ( num - 1 ) : zArrayElemNC(param,i*step)->e[axis] / s;
      t = zLimit( ts + ( te - ts ) * t, ts, te );
    }
    for( j=0; j<num_cross; j++ )
      zArrayElemNC(param,i*step+j*step_cross)->e[axis] = t;
  }
}

/* parameters on a NURBS curve / surface proportional to the chord length of points on a grid. */
zVec2DArray *zNURBS3DChordLengthParam(const zNURBS3D *nurbs, const zVec3DArray *point, int num1, int num2, zVec2DArray *param)
{
  if( _zNURBS3DFitIsEmpty( nurbs ) ) return NULL;
  if( num1 < 1 || num2 < 1 || zArraySize(point) / num1 != num2 || zArraySize(point) % num1 != 0 ||
      zArraySize(param) != zArraySize(point) ){
    ZRUNERROR( ZEO_ERR_NURBS_FIT_SIZEMISMATCH );
    return NULL;
  }
  _zNURBS3DChordLengthParamAxis( nurbs, zX, point, num1, num2, num2, 1, param );
  _zNURBS3DChordLengthParamAxis( nurbs, zY, point, num2, 1, num1, num2, param );
  return param;
}

/* B-spline parameter along an axis of a fitter. A curve has it only along the second axis. */
static zBSplineParam *_zNURBS3DFitParam(zNURBSFitter *fitter, int axis)
{
  return &fitter->param[axis-2+fitter->param_num];
}

/* check if the control points at an end of an axis (side = 0 for the start and 1 for the end) are on the
 * edge of a NURBS. */
static bool _zNURBS3DFitEdgeIsClamped(zNURBSFitter *fitter, int axis, int side)
{
  zBSplineParam *param;

  param = _zNURBS3DFitParam( fitter, axis );
  if( side == 0 ?
      zBSplineParamKnot(param,0) == zBSplineParamKnotS(param) :
      zBSplineParamKnot(param,zBSplineParamKnotNum(param)-1) == zBSplineParamKnotE(param) ) return true;
  ZRUNERROR( ZEO_ERR_NURBS_FIT_UNCLAMPED );
  return false;
}

/* find a point at a corner of a NURBS. An axis with only one control point is ignored. */
static const zVec3D *_zNURBS3DFitFindCorner(const zNURBS3D *nurbs, const zVec3DArray *point, const zVec2DArray *param, const int side[])
{
  int i, k;
  double t[2];

  for( i=0; i<2; i++ )
    t[i] = side[i] == 0 ? zNURBS3DKnotS(nurbs,i) : zNURBS3DKnotE(nurbs,i);
  for( k=0; k<zArraySize(point); k++ ){
    for( i=0; i<2; i++ )
      if( zNURBS3DCPNum(nurbs,i) > 1 && zArrayElemNC(param,k)->e[i] != t[i] ) break;
    if( i == 2 ) return zArrayElemNC(point,k);
  }
  ZRUNERROR( ZEO_ERR_NURBS_FIT_NOCORNER );
  return NULL;
}

/* fix control points at the corners of a NURBS on the corresponding points. */
static bool _zNURBS3DFitFixCorner(const zNURBS3D *nurbs, const zVec3DArray *point, const zVec2DArray *param, zNURBSFitter *fitter)
{
  int i, k, side[2];
  const zVec3D *p;

  for( i=0; i<2; i++ )
    if( zNURBS3DCPNum(nurbs,i) > 1 &&
        ( !_zNURBS3DFitEdgeIsClamped( fitter, i, 0 ) || !_zNURBS3DFitEdgeIsClamped( fitter, i, 1 ) ) ) return false;
  for( side[0]=0; side[0]<zMin(zNURBS3DCPNum(nurbs,0),2); side[0]++ )
    for( side[1]=0; side[1]<zMin(zNURBS3DCPNum(nurbs,1),2); side[1]++ ){
      if( !( p = _zNURBS3DFitFindCorner( nurbs, point, param, side ) ) ) return false;
      k = side[0] * ( zNURBS3DCPNum(nurbs,0) - 1 ) * zNURBS3DCPNum(nurbs,1) + side[1] * ( zNURBS3DCPNum(nurbs,1) - 1 );
      zRawVecCopy( p->e, zNURBSFitterCP(fitter,k), 3 );
      fitter->cp_is_fixed[k] = true;
    }
  return true;
}

/* fix control points and weights on the edges of a NURBS at the current values. An axis with only one
 * control point is ignored. */
static bool _zNURBS3DFitFixEdge(const zNURBS3D *nurbs, int flag, zNURBSFitter *fitter)
{
  static const int edge[2][2] = {
    { ZEO_NURBS3D_FIT_FIX_EDGE_US, ZEO_NURBS3D_FIT_FIX_EDGE_UE },
    { ZEO_NURBS3D_FIT_FIX_EDGE_VS, ZEO_NURBS3D_FIT_FIX_EDGE_VE },
  };
  int axis, side, index[2], k;

  for( axis=0; axis<2; axis++ )
    for( side=0; side<2; side++ ){
      if( !( flag & edge[axis][side] ) || zNURBS3DCPNum(nurbs,axis) == 1 ) continue;
      if( !_zNURBS3DFitEdgeIsClamped( fitter, axis, side ) ) return false;
      index[axis] = side * ( zNURBS3DCPNum(nurbs,axis) - 1 );
      for( index[1-axis]=0; index[1-axis]<zNURBS3DCPNum(nurbs,1-axis); index[1-axis]++ ){
        k = index[0] * zNURBS3DCPNum(nurbs,1) + index[1];
        zRawVecCopy( zNURBS3DCP(nurbs,index[0],index[1])->e, zNURBSFitterCP(fitter,k), 3 );
        fitter->cp_is_fixed[k] = fitter->weight_is_fixed[k] = true;
      }
    }
  return true;
}

/* set knots of a fitter along an axis at even intervals including those out of the range, which is kept. */
static void _zNURBS3DFitSetPeriodicKnot(zNURBSFitter *fitter, int axis)
{
  zBSplineParam *param;
  double ts, te;
  int i, n;

  param = _zNURBS3DFitParam( fitter, axis );
  ts = zBSplineParamKnotS(param);
  te = zBSplineParamKnotE(param);
  n = zBSplineParamCPNum(param) - param->order;
  for( i=0; i<zBSplineParamKnotNum(param); i++ )
    zBSplineParamSetKnot( param, i, ts + ( te - ts ) * ( i - param->order ) / n );
  zBSplineParamSetKnot( param, param->order, ts ); /* to be exact */
  zBSplineParamSetKnot( param, param->order+n, te );
}

/* make control points at the both ends of axes coincide. An axis with only one control point is ignored. */
static bool _zNURBS3DFitClose(const zNURBS3D *nurbs, int flag, zNURBSFitter *fitter)
{
  static const int flag_close[] = { ZEO_NURBS3D_FIT_CLOSE_U, ZEO_NURBS3D_FIT_CLOSE_V };
  static const int flag_join[] = { ZEO_NURBS3D_FIT_JOIN_U, ZEO_NURBS3D_FIT_JOIN_V };
  int axis, i, j, k, n[2]; /* n: number of independent control points along each axis */

  for( axis=0; axis<2; axis++ ){
    n[axis] = zNURBS3DCPNum(nurbs,axis);
    if( n[axis] == 1 ) continue;
    if( flag & flag_close[axis] ){
      if( flag & ZM_NURBS_FIT_KNOT ){
        ZRUNERROR( ZEO_ERR_NURBS_FIT_CLOSED_KNOT );
        return false;
      }
      _zNURBS3DFitSetPeriodicKnot( fitter, axis );
      n[axis] -= zNURBS3DOrder(nurbs,axis);
    } else
    if( flag & flag_join[axis] ){
      if( !_zNURBS3DFitEdgeIsClamped( fitter, axis, 0 ) || !_zNURBS3DFitEdgeIsClamped( fitter, axis, 1 ) ) return false;
      n[axis]--;
    }
  }
  for( k=0, i=0; i<zNURBS3DCPNum(nurbs,0); i++ )
    for( j=0; j<zNURBS3DCPNum(nurbs,1); j++, k++ )
      fitter->cp_same[k] = ( i % n[0] ) * zNURBS3DCPNum(nurbs,1) + j % n[1];
  return true;
}

/* move constraints of control points to the independent ones which they coincide with, unless the latter are
 * already fixed. Those on the fixed edges, the weights of which are also fixed, are prior to the corners. */
static void _zNURBS3DFitMoveFix(zNURBSFitter *fitter)
{
  int i, k;

  for( i=0; i<fitter->cp_num; i++ ){
    if( ( k = fitter->cp_same[i] ) == i ) continue;
    if( fitter->cp_is_fixed[i] &&
        ( !fitter->cp_is_fixed[k] || ( fitter->weight_is_fixed[i] && !fitter->weight_is_fixed[k] ) ) ){
      zRawVecCopy( zNURBSFitterCP(fitter,i), zNURBSFitterCP(fitter,k), 3 );
      fitter->cp_is_fixed[k] = true;
    }
    if( fitter->weight_is_fixed[i] && !fitter->weight_is_fixed[k] ){
      fitter->weight[k] = fitter->weight[i];
      fitter->weight_is_fixed[k] = true;
    }
  }
}

/* set points, parameters, weights and constraints for a fitter. A curve has parameters only along the
 * second axis. */
static bool _zNURBS3DFitSet(const zNURBS3D *nurbs, const zVec3DArray *point, const zVec2DArray *param, int flag, zNURBSFitter *fitter)
{
  int i, j, k;

  for( k=0; k<zArraySize(point); k++ ){
    zRawVecCopy( zArrayElemNC(point,k)->e, zNURBSFitterPoint(fitter,k), 3 );
    zRawVecCopy( zArrayElemNC(param,k)->e+2-fitter->param_num, zNURBSFitterParam(fitter,k), fitter->param_num );
  }
  for( k=0, i=0; i<zNURBS3DCPNum(nurbs,0); i++ )
    for( j=0; j<zNURBS3DCPNum(nurbs,1); j++, k++ )
      fitter->weight[k] = zNURBS3DWeight(nurbs,i,j);
  if( !_zNURBS3DFitClose( nurbs, flag, fitter ) ) return false; /* knots are possibly replaced */
  if( ( flag & ZM_NURBS_FIT_FIX_END ) && !_zNURBS3DFitFixCorner( nurbs, point, param, fitter ) ) return false;
  if( !_zNURBS3DFitFixEdge( nurbs, flag, fitter ) ) return false;
  _zNURBS3DFitMoveFix( fitter );
  return true;
}

/* get the solution from a fitter. */
static void _zNURBS3DFitGet(const zNURBSFitter *fitter, int flag, zNURBS3D *nurbs, zVec2DArray *param)
{
  int i, j, k;

  for( k=0, i=0; i<zNURBS3DCPNum(nurbs,0); i++ )
    for( j=0; j<zNURBS3DCPNum(nurbs,1); j++, k++ ){
      zRawVecCopy( zNURBSFitterCP(fitter,k), zNURBS3DCP(nurbs,i,j)->e, 3 );
      zNURBS3DSetWeight( nurbs, i, j, fitter->weight[k] );
    }
  for( i=0; i<fitter->param_num; i++ )
    zVecCopyNC( fitter->param[i].knot, nurbs->param[2-fitter->param_num+i].knot );
  if( param && ( flag & ZM_NURBS_FIT_PARAM ) )
    for( k=0; k<zArraySize(param); k++ )
      zRawVecCopy( zNURBSFitterParam(fitter,k), zArrayElemNC(param,k)->e+2-fitter->param_num, fitter->param_num );
}

/* fit a NURBS curve / surface to points. */
int zNURBS3DFit(zNURBS3D *nurbs, const zVec3DArray *point, zVec2DArray *param, int flag, double tol, int iter)
{
  zNURBSFitter fitter;
  zVec2DArray param_chord;
  bool is_curve;
  int ret = -1;

  if( _zNURBS3DFitIsEmpty( nurbs ) ) return -1;
  if( zArraySize(point) == 0 || ( param && zArraySize(param) != zArraySize(point) ) ){
    ZRUNERROR( ZEO_ERR_NURBS_FIT_SIZEMISMATCH );
    return -1;
  }
  is_curve = zNURBS3DCPNum(nurbs,0) == 1;
  if( !param && !is_curve ){
    ZRUNERROR( ZEO_ERR_NURBS_FIT_NOPARAM );
    return -1;
  }
  zArrayInit( &param_chord );
  zNURBSFitterInit( &fitter );
  if( !param ){
    zVec2DArrayAlloc( &param_chord, zArraySize(point) );
    if( zArraySize(&param_chord) == 0 ) return -1;
    zNURBS3DChordLengthParam( nurbs, point, 1, zArraySize(point), &param_chord );
  }
  if( zNURBSFitterAlloc( &fitter, &nurbs->param[is_curve ? 1 : 0], is_curve ? NULL : &nurbs->param[1], 3, zArraySize(point) ) &&
      _zNURBS3DFitSet( nurbs, point, param ? param : &param_chord, flag, &fitter ) &&
      ( ret = zNURBSFitterSolve( &fitter, flag, tol, iter ) ) >= 0 )
    _zNURBS3DFitGet( &fitter, flag, nurbs, param );
  zNURBSFitterFree( &fitter );
  zVec2DArrayFree( &param_chord );
  return ret;
}

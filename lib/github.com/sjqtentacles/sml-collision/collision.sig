(* collision.sig

   2D collision detection in pure Standard ML, built on the sml-glm Vec2 type.

   Shapes supported: axis-aligned bounding boxes, circles, segments, and convex
   polygons (vertices in counter-clockwise order). Polygon/polygon and
   polygon/AABB tests use the Separating Axis Theorem (SAT).

   Conventions:
   - `overlap a b` is a pure boolean intersection test. Boundary contact (e.g.
     two AABBs that share an edge, two circles exactly r1+r2 apart) counts as
     overlapping: the tests are closed (>= / <=).
   - `collide a b` returns SOME manifold when the shapes intersect, with a
     unit contact normal, a penetration `depth`, and one or more approximate
     contact points. Moving the second shape by `depth` along the normal
     separates the two, and no shorter move does; `depth` is 0 when the shapes
     only touch.
   - `Poly []` overlaps nothing. A `Poly` of one or two points is a point or a
     segment.
   - All operations are pure and total; no exceptions are raised for ordinary
     inputs. *)

signature COLLISION =
sig
  (* The vendored sml-glm structure is re-exported so consumers can build
     vectors with `Collision.Glm.Vec2.v` without a separate import. *)
  structure Glm : GLM

  type vec2 = Glm.Vec2.t
  type aabb    = { min : vec2, max : vec2 }
  type circle  = { center : vec2, radius : real }
  type segment = { a : vec2, b : vec2 }

  datatype shape
    = AABB    of aabb
    | Circle  of circle
    | Segment of segment
    | Poly    of vec2 list   (* convex, CCW *)

  type manifold = { normal : vec2, depth : real, contacts : vec2 list }

  val overlap : shape -> shape -> bool
  val collide : shape -> shape -> manifold option

  (* Cell indices are limited to +-(2^30 - 1): everything further out, infinities
     included, shares the outermost cells, so `query` can return extra ids there
     but misses none. A shape with a NaN coordinate and `Poly []` cover no cell. *)
  structure Grid :
  sig
    type t
    val make   : real -> t
    val insert : t -> int -> shape -> t
    val remove : t -> int -> t
    val query  : t -> shape -> int list
    val clear  : t -> t
  end
end

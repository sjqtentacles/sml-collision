(* collision.sml — implementation of COLLISION on top of sml-glm Vec2. *)

structure Collision :> COLLISION =
struct
  structure Glm = Glm
  structure V = Glm.Vec2

  type vec2 = V.t
  type aabb    = { min : vec2, max : vec2 }
  type circle  = { center : vec2, radius : real }
  type segment = { a : vec2, b : vec2 }

  datatype shape
    = AABB    of aabb
    | Circle  of circle
    | Segment of segment
    | Poly    of vec2 list

  type manifold = { normal : vec2, depth : real, contacts : vec2 list }

  (* ------------------------------------------------------------------ *)
  (* small numeric helpers *)
  fun fmin (a : real, b) = if a < b then a else b
  fun fmax (a : real, b) = if a > b then a else b
  fun clampf (x, lo, hi) = if x < lo then lo else if x > hi then hi else x

  (* z component of the cross product of two vectors *)
  fun cross2 (u, w) = V.x u * V.y w - V.y u * V.x w

  (* negation that never yields a negative zero *)
  fun opposite u = V.sub (V.zero, u)

  (* Penetration of the interval [minA, maxA] with [minB, maxB]: how far B has
     to move to clear A, and whether that is in the positive direction. *)
  fun penetration (minA, maxA, minB, maxB) =
    let val up = maxA - minB and down = maxB - minA
    in if up <= down then (up, true) else (down, false) end

  (* ------------------------------------------------------------------ *)
  (* AABB helpers *)

  (* Normalize a box so min <= max on each axis. *)
  fun normBox { min, max } : aabb =
    let val (x0, x1) = (V.x min, V.x max)
        val (y0, y1) = (V.y min, V.y max)
    in { min = V.v (fmin (x0, x1), fmin (y0, y1)),
         max = V.v (fmax (x0, x1), fmax (y0, y1)) }
    end

  (* Axis-aligned bounding box that encloses a shape. *)
  fun aabbOf (AABB b) = normBox b
    | aabbOf (Circle { center, radius }) =
        let val r = Real.abs radius
        in { min = V.v (V.x center - r, V.y center - r),
             max = V.v (V.x center + r, V.y center + r) }
        end
    | aabbOf (Segment { a, b }) =
        { min = V.v (fmin (V.x a, V.x b), fmin (V.y a, V.y b)),
          max = V.v (fmax (V.x a, V.x b), fmax (V.y a, V.y b)) }
    | aabbOf (Poly pts) =
        (case pts of
           [] => { min = V.zero, max = V.zero }
         | p0 :: rest =>
             let fun step (p, (mnx, mny, mxx, mxy)) =
                       (fmin (mnx, V.x p), fmin (mny, V.y p),
                        fmax (mxx, V.x p), fmax (mxy, V.y p))
                 val (mnx, mny, mxx, mxy) =
                       List.foldl step (V.x p0, V.y p0, V.x p0, V.y p0) rest
             in { min = V.v (mnx, mny), max = V.v (mxx, mxy) } end)

  fun aabbOverlap (a : aabb) (b : aabb) =
    let val a = normBox a and b = normBox b
    in V.x (#min a) <= V.x (#max b) andalso V.x (#max a) >= V.x (#min b)
       andalso V.y (#min a) <= V.y (#max b) andalso V.y (#max a) >= V.y (#min b)
    end

  (* ------------------------------------------------------------------ *)
  (* circle helpers *)

  fun closestOnBox ({ min, max } : aabb) p =
    V.v (clampf (V.x p, V.x min, V.x max), clampf (V.y p, V.y min, V.y max))

  fun aabbCircleOverlap (b : aabb) ({ center, radius } : circle) =
    let val b = normBox b
        val cp = closestOnBox b center
        val d2 = V.lengthSq (V.sub (center, cp))
        val r = Real.abs radius
    in d2 <= r * r
    end

  fun circleOverlap (c1 : circle) (c2 : circle) =
    let val d2 = V.lengthSq (V.sub (#center c1, #center c2))
        val rs = Real.abs (#radius c1) + Real.abs (#radius c2)
    in d2 <= rs * rs
    end

  (* ------------------------------------------------------------------ *)
  (* polygon / SAT helpers *)

  (* The polygon representation used internally for SAT: a vertex list. *)
  fun boxToPoly ({ min, max } : aabb) =
    [ min, V.v (V.x max, V.y min), max, V.v (V.x min, V.y max) ]

  fun shapeToPoly (AABB b)  = SOME (boxToPoly (normBox b))
    | shapeToPoly (Poly ps) = SOME ps
    | shapeToPoly (Segment { a, b }) = SOME [a, b]
    | shapeToPoly (Circle _) = NONE

  (* Edge normals (not normalized) for a polygon's edges. *)
  fun edgeNormals pts =
    let val n = List.length pts
        val arr = Vector.fromList pts
        fun edgeNormal i =
          let val p = Vector.sub (arr, i)
              val q = Vector.sub (arr, (i + 1) mod n)
              val ex = V.x q - V.x p
              val ey = V.y q - V.y p
          in V.v (~ey, ex)   (* perpendicular *)
          end
    in if n < 2 then []
       else List.tabulate (n, edgeNormal)
    end

  (* Project polygon vertices onto axis; return (min, max). *)
  fun project (axis, pts) =
    case pts of
      [] => (0.0, 0.0)
    | p0 :: rest =>
        let val d0 = V.dot (axis, p0)
            fun step (p, (lo, hi)) =
              let val d = V.dot (axis, p) in (fmin (lo, d), fmax (hi, d)) end
        in List.foldl step (d0, d0) rest end

  (* SAT for two convex polygons. Returns SOME (normal, depth) when they
     overlap, where depth is the smallest distance that separates them and
     normal is the unit direction in which to move b to do so. NONE when a gap
     wider than `slack` exists, or when either polygon is empty. *)
  fun satWith slack ([], _) = NONE
    | satWith slack (_, []) = NONE
    | satWith slack (ptsA, ptsB) =
    let
      fun loop ([], best) = best
        | loop (axis :: rest, best) =
            let val len = V.length axis
            in if len < 1.0E~12 then loop (rest, best)
               else
                 let val n = V.scale (1.0 / len, axis)
                     val (minA, maxA) = project (n, ptsA)
                     val (minB, maxB) = project (n, ptsB)
                 in if minB - maxA > slack orelse minA - maxB > slack
                    then NONE
                    else
                      let val (d, forward) = penetration (minA, maxA, minB, maxB)
                          val d = fmax (d, 0.0)
                          val better =
                            case best of
                              NONE => true
                            | SOME (_, d') => d < d'
                      in loop (rest,
                               if better
                               then SOME (if forward then n else opposite n, d)
                               else best)
                      end
                 end
            end
        (* A point, a segment or a flat polygon has no edge normal that separates
           it from another shape on the same line. The coordinate axes do: two
           distinct points differ in x or in y. *)
        val axes = edgeNormals ptsA @ edgeNormals ptsB
                   @ [V.v (1.0, 0.0), V.v (0.0, 1.0)]
    in loop (axes, NONE) end

  val satPolys = satWith 0.0

  (* ------------------------------------------------------------------ *)
  (* segment / point helpers *)

  fun pointInBox (b : aabb) p =
    let val b = normBox b
    in V.x p >= V.x (#min b) andalso V.x p <= V.x (#max b)
       andalso V.y p >= V.y (#min b) andalso V.y p <= V.y (#max b)
    end

  fun pointInCircle ({ center, radius } : circle) p =
    V.lengthSq (V.sub (p, center)) <= Real.abs radius * Real.abs radius

  (* Closest point on segment [a,b] to point p. *)
  fun closestOnSeg (a, b) p =
    let val ab = V.sub (b, a)
        val len2 = V.lengthSq ab
    in if len2 < 1.0E~20 then a
       else
         let val t = clampf (V.dot (V.sub (p, a), ab) / len2, 0.0, 1.0)
         in V.add (a, V.scale (t, ab)) end
    end

  fun segCircleOverlap (a, b) (c : circle) =
    let val cp = closestOnSeg (a, b) (#center c)
    in V.lengthSq (V.sub (#center c, cp)) <= Real.abs (#radius c) * Real.abs (#radius c)
    end

  (* Do two segments that are not parallel cross? The parallel test compares
     the sine of the angle between them, so it does not depend on scale. *)
  fun parallel (r, s) =
    Real.abs (cross2 (r, s)) <= 1.0E~12 * V.length r * V.length s

  fun segSegCross (p1, p2) (q1, q2) =
    let val r = V.sub (p2, p1)
        val s = V.sub (q2, q1)
        val qp = V.sub (q1, p1)
    in
      not (parallel (r, s))
      andalso
        let val rxs = cross2 (r, s)
            val t = cross2 (qp, s) / rxs
            val u = cross2 (qp, r) / rxs
        in t >= 0.0 andalso t <= 1.0 andalso u >= 0.0 andalso u <= 1.0 end
    end

  (* Do two segments on one line share a point? Either may be a single point;
     two single points must be equal. *)
  fun segSegCollinear (p1, p2) (q1, q2) =
    let val r = V.sub (p2, p1)
        val s = V.sub (q2, q1)
        val qp = V.sub (q1, p1)
        val d = if V.lengthSq r >= V.lengthSq s then r else s
        val len = V.length d
        (* is q1 on the line through p1 along d, up to rounding? *)
        fun sameLine () =
          Real.abs (cross2 (qp, d)) <= 1.0E~12 * len * fmax (len, V.length qp)
        fun along u = V.dot (u, d)
        val (r1, q1', q2') = (along r, along qp, along (V.add (qp, s)))
    in
      if len <= 0.0 then V.equal (p1, q1)
      else
        parallel (r, s) andalso sameLine ()
        andalso fmax (0.0, r1) >= fmin (q1', q2')
        andalso fmax (q1', q2') >= fmin (0.0, r1)
    end

  fun segSegOverlap (a1, b1) (a2, b2) =
    V.equal (a1, a2) orelse V.equal (a1, b2) orelse V.equal (b1, a2)
    orelse V.equal (b1, b2) orelse segSegCross (a1, b1) (a2, b2)
    orelse segSegCollinear (a1, b1) (a2, b2)

  (* Segment vs AABB: true if either endpoint is inside, or the segment
     crosses any box edge. We treat the box as 4 edges (segments). *)
  fun segBoxOverlap (a, b) (bx : aabb) =
    let val bx = normBox bx
    in pointInBox bx a orelse pointInBox bx b
       orelse
       let val c00 = #min bx
           val c10 = V.v (V.x (#max bx), V.y (#min bx))
           val c11 = #max bx
           val c01 = V.v (V.x (#min bx), V.y (#max bx))
       in segSegCross (a, b) (c00, c10)
          orelse segSegCross (a, b) (c10, c11)
          orelse segSegCross (a, b) (c11, c01)
          orelse segSegCross (a, b) (c01, c00)
       end
    end

  (* ------------------------------------------------------------------ *)
  (* overlap dispatch *)

  fun overlap s1 s2 =
    case (s1, s2) of
      (AABB a, AABB b) => aabbOverlap (normBox a) (normBox b)
    | (Circle a, Circle b) => circleOverlap a b
    | (AABB b, Circle c) => aabbCircleOverlap b c
    | (Circle c, AABB b) => aabbCircleOverlap b c
    | (Segment { a, b }, Circle c) => segCircleOverlap (a, b) c
    | (Circle c, Segment { a, b }) => segCircleOverlap (a, b) c
    | (Segment { a, b }, AABB bx) => segBoxOverlap (a, b) bx
    | (AABB bx, Segment { a, b }) => segBoxOverlap (a, b) bx
    | (Segment { a = a1, b = b1 }, Segment { a = a2, b = b2 }) =>
        segSegOverlap (a1, b1) (a2, b2)
    | _ =>
        (* anything involving a Poly (and Poly/Circle) goes through SAT,
           with Circle approximated by sampling its support is overkill;
           for Poly/Circle we fall back to nearest-edge distance. *)
        (case (shapeToPoly s1, shapeToPoly s2) of
           (SOME pa, SOME pb) => Option.isSome (satPolys (pa, pb))
         | (SOME pa, NONE) => polyCircleOverlap pa (asCircle s2)
         | (NONE, SOME pb) => polyCircleOverlap pb (asCircle s1)
         | (NONE, NONE) => circleOverlap (asCircle s1) (asCircle s2))

  and asCircle (Circle c) = c
    | asCircle _ = { center = V.zero, radius = 0.0 }

  (* Half-plane test for a convex polygon of either orientation: p is inside if
     it lies on one side of every edge. The tolerance is a distance: 1e-9 of the
     length l at hand up to l = 1, then 1e-9 until 1e-12 of l is more, so that it
     stays far below one unit for large polygons. Some side must be clearly non-zero: a point, a segment or a
     flat polygon has no inside. *)
  and pointInPoly pts p =
    let val n = List.length pts
        val arr = Vector.fromList pts
        fun side i =
          let val a = Vector.sub (arr, i)
              val b = Vector.sub (arr, (i + 1) mod n)
              val e = V.sub (b, a)
              val w = V.sub (p, a)
              val s = cross2 (e, w)
              val l = fmax (V.length e, V.length w)
              val tol = V.length e * fmin (1.0E~9 * l, fmax (1.0E~9, 1.0E~12 * l))
          in if Real.abs s <= tol then 0 else if s > 0.0 then 1 else ~1 end
        val sides = List.tabulate (n, side)
    in (List.exists (fn s => s > 0) sides andalso List.all (fn s => s >= 0) sides)
       orelse
       (List.exists (fn s => s < 0) sides andalso List.all (fn s => s <= 0) sides)
    end

  (* Polygon vs circle: circle overlaps polygon iff its center is inside the
     polygon or within radius of some edge. *)
  and polyCircleOverlap pts (c : circle) =
    let
      val r2 = Real.abs (#radius c) * Real.abs (#radius c)
      val n = List.length pts
      val arr = Vector.fromList pts
      fun edgeNear i =
        let val a = Vector.sub (arr, i)
            val b = Vector.sub (arr, (i + 1) mod n)
            val cp = closestOnSeg (a, b) (#center c)
        in V.lengthSq (V.sub (#center c, cp)) <= r2 end
    in
      if n = 0 then false
      else pointInPoly pts (#center c)
           orelse List.exists edgeNear (List.tabulate (n, fn i => i))
    end

  (* ------------------------------------------------------------------ *)
  (* collide dispatch — manifolds *)

  fun aabbCollide (a : aabb) (b : aabb) : manifold option =
    let val a = normBox a and b = normBox b
    in if not (aabbOverlap a b) then NONE
       else
         let
           (* distance that separates the boxes on each axis *)
           val (ox, right) =
             penetration (V.x (#min a), V.x (#max a), V.x (#min b), V.x (#max b))
           val (oy, up) =
             penetration (V.y (#min a), V.y (#max a), V.y (#min b), V.y (#max b))
           val ca = V.scale (0.5, V.add (#min a, #max a))
           val cb = V.scale (0.5, V.add (#min b, #max b))
           val contact = V.scale (0.5, V.add (ca, cb))
         in
           if ox <= oy then
             let val sign = if right then 1.0 else ~1.0
             in SOME { normal = V.v (sign, 0.0), depth = ox, contacts = [contact] } end
           else
             let val sign = if up then 1.0 else ~1.0
             in SOME { normal = V.v (0.0, sign), depth = oy, contacts = [contact] } end
         end
    end

  fun circleCollide (c1 : circle) (c2 : circle) : manifold option =
    let val d = V.sub (#center c2, #center c1)
        val dist = V.length d
        val rs = Real.abs (#radius c1) + Real.abs (#radius c2)
    in if dist > rs then NONE
       else
         let val normal =
                   if dist < 1.0E~12 then V.v (1.0, 0.0)
                   else V.scale (1.0 / dist, d)
             val depth = rs - dist
             val contact = V.add (#center c1, V.scale (Real.abs (#radius c1), normal))
         in SOME { normal = normal, depth = depth, contacts = [contact] } end
    end

  (* Manifold of a non-empty polygon (possibly a point or segment) and a circle
     known to overlap it. The normal points from the polygon to the circle and
     the contact is the point of the polygon's boundary nearest the center. *)
  fun polyCircleCollide pts ({ center, radius } : circle) : manifold =
    let
      val r = Real.abs radius
      val n = List.length pts
      val arr = Vector.fromList pts
      fun edge i =
        let val a = Vector.sub (arr, i)
            val b = Vector.sub (arr, (i + 1) mod n)
            val cp = closestOnSeg (a, b) center
        in (V.length (V.sub (center, cp)), cp, V.sub (b, a)) end
      fun nearer (e as (d, _, _), best as (d', _, _)) = if d < d' then e else best
      (* a repeated vertex gives an edge without a direction: skip it *)
      val (dist, cp, e) =
        case List.filter (fn (_, _, e) => V.length e > 0.0) (List.tabulate (n, edge)) of
          [] => edge 0
        | first :: rest => List.foldl nearer first rest
      val len = V.length e
    in
      (* a distance that is only rounding error gives no usable direction *)
      if dist > 1.0E~12 * fmax (r, len) andalso not (pointInPoly pts center) then
        { normal = V.scale (1.0 / dist, V.sub (center, cp)),
          depth = fmax (r - dist, 0.0), contacts = [cp] }
      else
        (* center inside, or on an edge: leave through the nearest edge *)
        let
          val perp = if len > 0.0 then V.v (V.y e / len, 0.0 - V.x e / len)
                     else V.v (1.0, 0.0)
          val inward = List.foldl
                         (fn (p, acc) => acc + V.dot (perp, V.sub (p, cp))) 0.0 pts
        in { normal = if inward > 0.0 then opposite perp else perp,
             depth = r + dist, contacts = [cp] }
        end
    end

  fun boxCircleCollide b (c : circle) : manifold =
    let val b = normBox b
        val cp = closestOnBox b (#center c)
        val d = V.sub (#center c, cp)
        val dist = V.length d
    in if dist > 0.0
       then { normal = V.scale (1.0 / dist, d),
              depth = fmax (Real.abs (#radius c) - dist, 0.0), contacts = [cp] }
       else polyCircleCollide (boxToPoly b) c
    end

  fun shapeCircleCollide (AABB b) c = boxCircleCollide b c
    | shapeCircleCollide (Segment { a, b }) c = polyCircleCollide [a, b] c
    | shapeCircleCollide (Poly pts) c = polyCircleCollide pts c
    | shapeCircleCollide (Circle c0) c =
        polyCircleCollide [#center c0]
          { center = #center c,
            radius = Real.abs (#radius c0) + Real.abs (#radius c) }

  fun polyCollide sat (ptsA, ptsB) : manifold option =
    case sat (ptsA, ptsB) of
      NONE => NONE
    | SOME (normal, depth) =>
        let
          fun centroid pts =
            let val n = Real.fromInt (List.length pts)
                val sx = List.foldl (fn (p, s) => s + V.x p) 0.0 pts
                val sy = List.foldl (fn (p, s) => s + V.y p) 0.0 pts
            in V.v (sx / n, sy / n) end
          val contact = V.scale (0.5, V.add (centroid ptsA, centroid ptsB))
        in SOME { normal = normal, depth = depth, contacts = [contact] } end

  fun collide s1 s2 =
    case (s1, s2) of
      (AABB a, AABB b) => aabbCollide a b
    | (Circle a, Circle b) => circleCollide a b
    | (_, Circle c) =>
        if overlap s1 s2 then SOME (shapeCircleCollide s1 c) else NONE
    | (Circle c, _) =>
        if overlap s1 s2 then
          let val { normal, depth, contacts } = shapeCircleCollide s2 c
          in SOME { normal = opposite normal, depth = depth, contacts = contacts } end
        else NONE
    | _ =>
        (case (shapeToPoly s1, shapeToPoly s2) of
           (SOME pa, SOME pb) =>
             let fun exact () = polyCollide satPolys (pa, pb)
             in case (s1, s2) of
                  (Poly _, _) => exact ()
                | (_, Poly _) => exact ()
                | _ =>
                    (* `overlap` decides these pairs without SAT. Here SAT only
                       supplies normal and depth, so rounding cannot make the
                       two disagree. *)
                    if overlap s1 s2
                    then polyCollide (satWith Real.posInf) (pa, pb)
                    else NONE
             end
         | _ => NONE)

  (* ------------------------------------------------------------------ *)
  (* Grid — pure spatial hash over fixed-size square cells. *)

  structure Grid =
  struct
    type cell = int * int
    type range = { x0 : int, y0 : int, x1 : int, y1 : int }   (* inclusive *)
    type t = { cell : real,
               items : (int * shape) list,           (* id -> shape *)
               cells : (cell * int list) list,        (* cell -> ids *)
               wide : (int * range) list }            (* ids not listed in cells *)

    fun make c = { cell = if c > 0.0 then c else 1.0, items = [], cells = [], wide = [] }

    (* Cell indices are clamped to +-(2^30 - 1), so that they, and the width of
       a range, fit a 32-bit int on every compiler. *)
    val maxIndex = 1073741823
    fun cellOf size x =
      let val q = x / size
          val lim = Real.fromInt maxIndex
      in if q >= lim then maxIndex
         else if q <= ~lim then ~maxIndex
         else Real.floor q
      end

    (* Range of cells covered by a shape's AABB; NONE for a shape that covers
       nothing (an empty polygon, or a NaN coordinate). *)
    fun hasNan sh =
      let fun nan p = Real.isNan (V.x p) orelse Real.isNan (V.y p)
      in case sh of
           AABB { min, max } => nan min orelse nan max
         | Circle { center, radius } => nan center orelse Real.isNan radius
         | Segment { a, b } => nan a orelse nan b
         | Poly pts => List.exists nan pts
      end

    fun rangeOf _ (Poly []) = NONE
      | rangeOf size sh =
          if hasNan sh then NONE else
          let val b = aabbOf sh
              val (ax, ay, bx, by) = (V.x (#min b), V.y (#min b),
                                      V.x (#max b), V.y (#max b))
              fun bad x = Real.isNan (x / size)
          in if bad ax orelse bad ay orelse bad bx orelse bad by then NONE
             else SOME { x0 = cellOf size ax, y0 = cellOf size ay,
                         x1 = cellOf size bx, y1 = cellOf size by }
          end

    (* A shape over more cells than this is kept in `wide`, not in each cell. *)
    val maxCells = 4096
    fun isWide ({ x0, y0, x1, y1 } : range) =
      let val w = x1 - x0 + 1 and h = y1 - y0 + 1
      in w > maxCells orelse h > maxCells orelse w * h > maxCells end

    fun cellsOf ({ x0, y0, x1, y1 } : range) =
      let val xs = List.tabulate (x1 - x0 + 1, fn i => x0 + i)
          val ys = List.tabulate (y1 - y0 + 1, fn j => y0 + j)
      in List.concat (List.map (fn ix => List.map (fn iy => (ix, iy)) ys) xs)
      end

    fun meets (a : range, b : range) =
      #x0 a <= #x1 b andalso #x0 b <= #x1 a
      andalso #y0 a <= #y1 b andalso #y0 b <= #y1 a

    fun addToCell (cells, key, id) =
      let fun go [] = [(key, [id])]
            | go ((k, ids) :: rest) =
                if k = key then (k, id :: ids) :: rest
                else (k, ids) :: go rest
      in go cells end

    fun removeId (cells, id) =
      List.mapPartial
        (fn (k, ids) =>
           case List.filter (fn i => i <> id) ids of
             [] => NONE
           | kept => SOME (k, kept))
        cells

    fun remove (g : t) id =
      { cell = #cell g,
        items = List.filter (fn (i, _) => i <> id) (#items g),
        cells = removeId (#cells g, id),
        wide = List.filter (fn (i, _) => i <> id) (#wide g) }

    fun insert (g : t) id sh =
      let val g = remove g id   (* re-insert semantics *)
          val (cells, wide) =
            case rangeOf (#cell g) sh of
              NONE => (#cells g, #wide g)
            | SOME rg =>
                if isWide rg then (#cells g, (id, rg) :: #wide g)
                else (List.foldl (fn (k, cs) => addToCell (cs, k, id))
                                 (#cells g) (cellsOf rg),
                      #wide g)
      in { cell = #cell g, items = (id, sh) :: #items g, cells = cells, wide = wide } end

    fun clear (g : t) = { cell = #cell g, items = [], cells = [], wide = [] }

    fun query (g : t) sh =
      let fun idsIn key =
            case List.find (fn (k, _) => k = key) (#cells g) of
              SOME (_, ids) => ids
            | NONE => []
          fun inCells rg =
            if isWide rg then
              (* fewer stored cells than covered ones: walk the stored cells *)
              List.concat (List.map
                (fn ((x, y), ids) =>
                   if meets ({ x0 = x, y0 = y, x1 = x, y1 = y }, rg) then ids else [])
                (#cells g))
            else List.concat (List.map idsIn (cellsOf rg))
          val raw =
            case rangeOf (#cell g) sh of
              NONE => []
            | SOME rg =>
                inCells rg
                @ List.map #1 (List.filter (fn (_, r) => meets (r, rg)) (#wide g))
          (* dedup preserving order *)
          fun dedup ([], _) = []
            | dedup (x :: xs, seen) =
                if List.exists (fn s => s = x) seen then dedup (xs, seen)
                else x :: dedup (xs, x :: seen)
      in dedup (raw, []) end
  end
end

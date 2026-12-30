(* test.sml — tests for sml-collision. *)
structure Tests =
struct
  open Collision
  structure V = Collision.Glm.Vec2

  (* Forced-decimal formatter: deterministic across MLton and Poly/ML
     (always a decimal point, leading "-" not "~", fixed 6 dp). *)
  fun fmtReal r =
    let val s = if Real.signBit r then "-" else ""
        val a = Real.abs r
        val scaled = Real.realRound (a * 1000000.0)
        val whole = Real.floor (scaled / 1000000.0)
        val frac  = Real.floor scaled - whole * 1000000
    in s ^ Int.toString whole ^ "." ^ StringCvt.padLeft #"0" 6 (Int.toString frac) end

  (* local real-approx helper *)
  val eps = 1.0E~6
  fun checkReal name (expected, actual) =
    Harness.check (name ^ " (" ^ fmtReal expected ^ " ~ " ^ fmtReal actual ^ ")")
                  (Real.abs (expected - actual) < eps)

  fun v (x, y) = V.v (x, y)

  (* a unit AABB with corner at (ox,oy) and size 1x1 *)
  fun box (ox, oy) = AABB { min = v (ox, oy), max = v (ox + 1.0, oy + 1.0) }
  fun circ (cx, cy, r) = Circle { center = v (cx, cy), radius = r }

  (* unit square as a CCW polygon with lower-left corner at (ox,oy) *)
  fun sqPoly (ox, oy) =
    Poly [ v (ox, oy), v (ox + 1.0, oy), v (ox + 1.0, oy + 1.0), v (ox, oy + 1.0) ]

  fun run () =
    let
      val () = Harness.reset ()

      (* ---------------------------------------------------------------- *)
      val () = Harness.section "AABB vs AABB overlap"
      val () = Harness.checkBool "overlapping (offset 0.5)"
                 (true, overlap (box (0.0, 0.0)) (box (0.5, 0.5)))
      val () = Harness.checkBool "touching exactly (offset 1.0) -> closed true"
                 (true, overlap (box (0.0, 0.0)) (box (1.0, 0.0)))
      val () = Harness.checkBool "separated (offset 2.0)"
                 (false, overlap (box (0.0, 0.0)) (box (2.0, 0.0)))
      val () = Harness.checkBool "separated on y only"
                 (false, overlap (box (0.0, 0.0)) (box (0.5, 2.0)))

      (* ---------------------------------------------------------------- *)
      val () = Harness.section "AABB vs AABB collide"
      val () =
        case collide (box (0.0, 0.0)) (box (0.5, 0.0)) of
          NONE => Harness.check "offset 0.5 on x -> SOME manifold" false
        | SOME { normal, depth, contacts } =>
            (Harness.check "depth > 0" (depth > 0.0);
             checkReal "depth ~ 0.5" (0.5, depth);
             Harness.check "normal points along x"
               (Real.abs (V.x normal) > Real.abs (V.y normal));
             Harness.check "has a contact point" (not (List.null contacts)))
      val () = Harness.checkBool "separated boxes -> NONE"
                 (true, not (Option.isSome (collide (box (0.0,0.0)) (box (3.0,0.0)))))
      val () =
        case collide (box (0.0, 0.0)) (box (0.0, 0.4)) of
          NONE => Harness.check "y-overlap -> SOME manifold" false
        | SOME { normal, depth, ... } =>
            (checkReal "depth ~ 0.6 on y axis" (0.6, depth);
             Harness.check "normal points along y"
               (Real.abs (V.y normal) > Real.abs (V.x normal)))

      (* ---------------------------------------------------------------- *)
      val () = Harness.section "Circle vs Circle overlap"
      val () = Harness.checkBool "concentric"
                 (true, overlap (circ (0.0,0.0,1.0)) (circ (0.0,0.0,0.5)))
      val () = Harness.checkBool "exactly r1+r2 apart -> boundary true"
                 (true, overlap (circ (0.0,0.0,1.0)) (circ (3.0,0.0,2.0)))
      val () = Harness.checkBool "farther apart -> false"
                 (false, overlap (circ (0.0,0.0,1.0)) (circ (3.1,0.0,2.0)))
      val () =
        case collide (circ (0.0,0.0,1.0)) (circ (1.5,0.0,1.0)) of
          NONE => Harness.check "overlapping circles -> SOME" false
        | SOME { normal, depth, ... } =>
            (checkReal "depth ~ 0.5" (0.5, depth);
             checkReal "normal is unit length" (1.0, V.length normal);
             Harness.check "normal points along +x" (V.x normal > 0.0))

      (* ---------------------------------------------------------------- *)
      val () = Harness.section "AABB vs Circle"
      val () = Harness.checkBool "circle center inside box"
                 (true, overlap (box (0.0,0.0)) (circ (0.5,0.5,0.1)))
      val () = Harness.checkBool "circle far outside box"
                 (false, overlap (box (0.0,0.0)) (circ (5.0,5.0,0.5)))
      val () = Harness.checkBool "circle tangent to box edge -> boundary true"
                 (true, overlap (box (0.0,0.0)) (circ (1.5,0.5,0.5)))
      val () = Harness.checkBool "circle just past edge -> false"
                 (false, overlap (box (0.0,0.0)) (circ (1.6,0.5,0.5)))
      val () = Harness.checkBool "symmetric: circle then box"
                 (true, overlap (circ (0.5,0.5,0.1)) (box (0.0,0.0)))

      (* ---------------------------------------------------------------- *)
      val () = Harness.section "Poly SAT"
      val tri = Poly [ v (0.0, 0.0), v (2.0, 0.0), v (1.0, 1.7) ]
      val triFar = Poly [ v (10.0, 10.0), v (12.0, 10.0), v (11.0, 11.7) ]
      val () = Harness.checkBool "triangle overlaps itself" (true, overlap tri tri)
      val () = Harness.checkBool "triangle vs far translate -> false"
                 (false, overlap tri triFar)
      val () = Harness.checkBool "two unit squares overlapping (offset 0.5)"
                 (true, overlap (sqPoly (0.0,0.0)) (sqPoly (0.5,0.5)))
      val () = Harness.checkBool "two unit squares with clear gap -> false"
                 (false, overlap (sqPoly (0.0,0.0)) (sqPoly (3.0,0.0)))
      val () = Harness.checkBool "poly square vs AABB overlapping"
                 (true, overlap (sqPoly (0.0,0.0)) (box (0.5,0.5)))
      val () = Harness.checkBool "poly square vs AABB separated"
                 (false, overlap (sqPoly (0.0,0.0)) (box (5.0,5.0)))
      val () =
        case collide (sqPoly (0.0,0.0)) (sqPoly (0.5,0.0)) of
          NONE => Harness.check "overlapping polys -> SOME manifold" false
        | SOME { depth, ... } =>
            (Harness.check "poly collide depth > 0" (depth > 0.0);
             checkReal "poly collide depth ~ 0.5" (0.5, depth))

      (* ---------------------------------------------------------------- *)
      val () = Harness.section "Segment"
      val seg = Segment { a = v (0.5, 0.5), b = v (0.5, 0.5) }
      val () = Harness.checkBool "degenerate segment inside box"
                 (true, overlap seg (box (0.0,0.0)))
      val () = Harness.checkBool "degenerate segment outside box"
                 (false, overlap (Segment { a = v (5.0,5.0), b = v (5.0,5.0) }) (box (0.0,0.0)))
      val () = Harness.checkBool "point inside circle"
                 (true, overlap (Segment { a = v (0.0,0.0), b = v (0.0,0.0) }) (circ (0.0,0.0,1.0)))
      val () = Harness.checkBool "segment crossing box"
                 (true, overlap (Segment { a = v (~1.0,0.5), b = v (2.0,0.5) }) (box (0.0,0.0)))

      (* ---------------------------------------------------------------- *)
      val () = Harness.section "Grid spatial hash"
      val g0 = Grid.make 1.0
      val g1 = Grid.insert g0 1 (box (0.0, 0.0))
      val g2 = Grid.insert g1 2 (box (5.0, 5.0))
      val g3 = Grid.insert g2 3 (box (10.0, 10.0))
      (* query near id 1 only *)
      val near1 = Grid.query g3 (box (0.0, 0.0))
      val () = Harness.checkBool "query near box 1 returns id 1"
                 (true, List.exists (fn i => i = 1) near1)
      val () = Harness.checkBool "query near box 1 excludes id 3"
                 (false, List.exists (fn i => i = 3) near1)
      val near2 = Grid.query g3 (box (5.0, 5.0))
      val () = Harness.checkBool "query near box 2 returns id 2"
                 (true, List.exists (fn i => i = 2) near2)
      val () = Harness.checkBool "query near box 2 excludes id 1"
                 (false, List.exists (fn i => i = 1) near2)
      (* removal *)
      val g4 = Grid.remove g3 2
      val () = Harness.checkBool "after remove, id 2 gone"
                 (false, List.exists (fn i => i = 2) (Grid.query g4 (box (5.0,5.0))))
      (* clear *)
      val g5 = Grid.clear g3
      val () = Harness.checkBool "after clear, query empty"
                 (true, List.null (Grid.query g5 (box (0.0,0.0))))

      (* ---------------------------------------------------------------- *)
      fun poly ps = Poly (List.map v ps)
      fun rect (x0, y0, x1, y1) = AABB { min = v (x0, y0), max = v (x1, y1) }
      fun rectPoly (x0, y0, x1, y1) = poly [(x0,y0),(x1,y0),(x1,y1),(x0,y1)]
      fun seg (x0, y0, x1, y1) = Segment { a = v (x0, y0), b = v (x1, y1) }
      fun move d s =
        case s of
          AABB { min, max } => AABB { min = V.add (min, d), max = V.add (max, d) }
        | Circle { center, radius } => Circle { center = V.add (center, d), radius = radius }
        | Segment { a, b } => Segment { a = V.add (a, d), b = V.add (b, d) }
        | Poly ps => Poly (List.map (fn p => V.add (p, d)) ps)
      (* expected depth; the normal must be unit length, give one contact, and
         separate the shapes when b moves by slightly more than the depth *)
      fun checkManifold name depth (a, b) =
        case collide a b of
          NONE => Harness.check (name ^ ": SOME manifold") false
        | SOME m =>
            (checkReal (name ^ ": depth") (depth, #depth m);
             checkReal (name ^ ": unit normal") (1.0, V.length (#normal m));
             Harness.checkInt (name ^ ": one contact") (1, List.length (#contacts m));
             Harness.checkBool (name ^ ": moving b separates")
               (false, overlap a (move (V.scale (#depth m + 1.0E~6, #normal m)) b)))
      fun checkNormal name (x, y) (a, b) =
        case collide a b of
          NONE => Harness.check name false
        | SOME { normal, ... } => Harness.check name (V.approx eps (v (x, y), normal))
      fun checkBoth name expected (a, b) =
        (Harness.checkBool (name ^ ": overlap") (expected, overlap a b);
         Harness.checkBool (name ^ ": overlap, swapped") (expected, overlap b a);
         Harness.checkBool (name ^ ": collide") (expected, Option.isSome (collide a b));
         Harness.checkBool (name ^ ": collide, swapped") (expected, Option.isSome (collide b a)))

      val () = Harness.section "Circle manifolds"
      val unitBox = box (0.0, 0.0)
      val () = checkManifold "circle inside box" 0.6 (unitBox, circ (0.5,0.5,0.1))
      val () = checkManifold "circle at box face" 0.25 (unitBox, circ (1.25,0.5,0.5))
      val () = checkNormal "box to circle is +x" (1.0, 0.0) (unitBox, circ (1.25,0.5,0.5))
      val () = checkNormal "circle to box is -x" (~1.0, 0.0) (circ (1.25,0.5,0.5), unitBox)
      val () = checkManifold "circle at box corner" 0.5 (unitBox, circ (1.3,1.4,1.0))
      val () = checkNormal "corner normal" (0.6, 0.8) (unitBox, circ (1.3,1.4,1.0))
      val () = checkManifold "center near right face" 0.6 (unitBox, circ (0.9,0.5,0.5))
      val () = checkNormal "leaves by the right face" (1.0, 0.0) (unitBox, circ (0.9,0.5,0.5))
      val () = checkManifold "circle touching box" 0.0 (unitBox, circ (1.5,0.5,0.5))
      val () = checkManifold "circle above segment" 0.5 (seg (0.0,0.0,2.0,0.0), circ (1.0,0.5,1.0))
      val () = checkManifold "circle past segment end" 0.5 (seg (0.0,0.0,2.0,0.0), circ (2.5,0.0,1.0))
      val () = checkManifold "center on segment" 1.0 (circ (0.5,0.5,1.0), seg (0.0,0.0,2.0,2.0))
      val () = checkManifold "center on point segment" 1.0 (seg (3.0,3.0,3.0,3.0), circ (3.0,3.0,1.0))
      val triangle = [(0.0,0.0),(4.0,0.0),(0.0,3.0)]
      val () = checkManifold "circle outside polygon edge" 0.5 (poly triangle, circ (2.0,~0.5,1.0))
      val () = checkManifold "circle inside polygon" 1.5 (poly triangle, circ (1.0,1.0,0.5))
      val () = checkManifold "circle inside clockwise polygon" 1.5
                 (poly (List.rev triangle), circ (1.0,1.0,0.5))
      val () = checkNormal "circle to polygon" (0.0, 1.0) (circ (2.0,~0.5,1.0), poly triangle)

      val () = Harness.section "Depth and normal when one projection contains the other"
      val () = checkManifold "nested boxes" 2.0 (rect (0.0,0.0,4.0,4.0), rect (1.0,1.0,2.0,2.0))
      val () = checkManifold "nested boxes, swapped" 2.0 (rect (1.0,1.0,2.0,2.0), rect (0.0,0.0,4.0,4.0))
      val () = checkManifold "nested polygons" 2.0
                 (rectPoly (0.0,0.0,4.0,4.0), rectPoly (1.0,1.0,2.0,2.0))
      val p1 = poly [(0.0,2.0),(5.0,0.0),(5.0,5.0)]
      val p2 = poly [(1.0,5.0),(3.0,0.0),(6.0,3.0)]
      val () = checkManifold "normal against the centroids" (17.0 / Math.sqrt 29.0) (p1, p2)
      val () = checkManifold "normal against the centroids, swapped" (17.0 / Math.sqrt 29.0) (p2, p1)

      val () = Harness.section "Collinear and degenerate segments"
      val base = seg (0.0,0.0,2.0,0.0)
      val () = checkBoth "collinear, overlapping" true (base, seg (1.0,0.0,3.0,0.0))
      val () = checkBoth "collinear, contained" true (base, seg (0.5,0.0,1.5,0.0))
      val () = checkBoth "collinear, reversed" true (base, seg (3.0,0.0,1.0,0.0))
      val () = checkBoth "collinear, touching" true (base, seg (2.0,0.0,3.0,0.0))
      val () = checkBoth "collinear, apart" false (base, seg (2.5,0.0,3.0,0.0))
      val () = checkBoth "parallel, apart" false (base, seg (0.0,1.0,2.0,1.0))
      val () = checkBoth "point on segment" true (seg (1.0,0.0,1.0,0.0), base)
      val () = checkBoth "point beyond segment" false (seg (3.0,0.0,3.0,0.0), base)
      val () = checkBoth "point beside segment" false (seg (1.0,1.0,1.0,1.0), base)
      val () = checkBoth "equal points" true (seg (1.0,1.0,1.0,1.0), seg (1.0,1.0,1.0,1.0))
      val () = checkBoth "different points" false (seg (1.0,1.0,1.0,1.0), seg (2.0,1.0,2.0,1.0))
      val () = checkBoth "diagonal, decimal coordinates" true
                 (seg (0.0,0.0,0.2,0.6), seg (0.1,0.3,0.3,0.9))
      val () = checkBoth "two-point polygons apart" false
                 (poly [(0.0,0.0),(1.0,0.0)], poly [(2.0,0.0),(3.0,0.0)])
      val () = checkBoth "two-point polygons overlapping" true
                 (poly [(0.0,0.0),(2.0,2.0)], poly [(1.0,1.0),(3.0,3.0)])
      val () = checkBoth "flat polygons apart" false
                 (poly [(0.0,0.0),(1.0,1.0),(2.0,2.0)], poly [(3.0,3.0),(4.0,4.0),(5.0,5.0)])

      val () = Harness.section "Degenerate polygons"
      val () = checkBoth "point polygon, far circle" false (poly [(0.0,0.0)], circ (100.0,100.0,1.0))
      val () = checkBoth "point polygon, near circle" true (poly [(0.0,0.0)], circ (0.5,0.0,1.0))
      val () = checkBoth "segment polygon, circle on its line" false
                 (poly [(0.0,0.0),(1.0,0.0)], circ (100.0,0.0,0.5))
      val () = checkBoth "flat polygon, circle on its line" false
                 (poly [(0.0,0.0),(1.0,0.0),(2.0,0.0)], circ (100.0,0.0,0.5))
      val centered = rectPoly (~0.5,~0.5,0.5,0.5)
      val () = checkBoth "empty polygon, polygon" false (Poly [], centered)
      val () = checkBoth "empty polygon, box" false (Poly [], rect (~1.0,~1.0,1.0,1.0))
      val () = checkBoth "empty polygon, segment" false (Poly [], seg (~1.0,0.0,1.0,0.0))
      val () = checkBoth "empty polygon, circle" false (Poly [], circ (0.0,0.0,1.0))
      val () = checkBoth "two empty polygons" false (Poly [], Poly [])

      val () = Harness.section "Small coordinates"
      val () = checkBoth "short segments cross" true
                 (seg (0.0,0.0,1.0E~7,0.0), seg (5.0E~8,~5.0E~8,5.0E~8,5.0E~8))
      val () = checkBoth "circle beyond a small triangle" false
                 (poly [(0.0,0.0),(1.0E~5,0.0),(0.0,1.0E~5)], circ (5.0E~5,5.0E~5,1.0E~6))
      val () = checkBoth "circle inside a small triangle" true
                 (poly [(0.0,0.0),(1.0E~5,0.0),(0.0,1.0E~5)], circ (3.0E~6,3.0E~6,1.0E~8))

      val () = Harness.section "Grid with huge and non-finite coordinates"
      fun ids name expected f =
        (case SOME (f ()) handle _ => NONE of
           NONE => Harness.check (name ^ ": raised") false
         | SOME got => Harness.checkIntList name (expected, got))
      val inf = Real.posInf
      val nan = inf - inf
      val everywhere = rect (Real.negInf, Real.negInf, inf, inf)
      val () = ids "circle at 3e9 is found there" [1] (fn () =>
                 Grid.query (Grid.insert g0 1 (circ (3.0E9,0.0,1.0))) (circ (3.0E9,0.0,1.0)))
      val () = ids "circle at -3e9 is not at the origin" [] (fn () =>
                 Grid.query (Grid.insert g0 1 (circ (~3.0E9,0.0,1.0))) (box (0.0,0.0)))
      val () = ids "query with an infinite box" [1,2] (fn () =>
                 Grid.query (Grid.insert g2 3 (box (~5.0,0.0))) (rect (0.0,0.0,inf,inf)))
      val () = ids "infinite box is found anywhere" [1,7] (fn () =>
                 Grid.query (Grid.insert g3 7 everywhere) (box (0.25,0.25)))
      val () = ids "infinite box can be removed" [1] (fn () =>
                 Grid.query (Grid.remove (Grid.insert g3 7 everywhere) 7) (box (0.25,0.25)))
      val () = ids "NaN query finds nothing" [] (fn () => Grid.query g3 (circ (nan,0.0,1.0)))
      val () = ids "NaN shape is never found" [] (fn () =>
                 Grid.query (Grid.insert g0 1 (circ (nan,nan,1.0))) everywhere)
      val () = ids "empty polygon is never found" [] (fn () =>
                 Grid.query (Grid.insert g0 1 (Poly [])) (box (0.0,0.0)))
      fun noNan name sh = ids name [] (fn () => Grid.query (Grid.insert g0 1 sh) everywhere)
      val () = noNan "segment with one NaN" (seg (nan,0.0,5.0,0.0))
      val () = noNan "box with one NaN" (rect (nan,0.0,5.0,1.0))
      val () = noNan "polygon with a NaN in the middle" (poly [(0.0,0.0),(nan,0.0),(1.0,1.0)])

      val () = Harness.section "Large polygons and repeated vertices"
      val large = rectPoly (0.0,0.0,1.0E9,1.0E9)
      val () = checkBoth "circle half a unit outside a 1e9 square" false
                 (large, circ (1.0E9+0.5,5.0E8,0.25))
      val () = checkManifold "circle reaching into a 1e9 square" 0.5
                 (large, circ (1.0E9+0.5,5.0E8,1.0))
      val () = checkManifold "center on a repeated vertex" 1.0
                 (poly [(0.0,0.0),(0.0,0.0),(2.0,1.0),(~2.0,1.0)], circ (0.0,0.0,1.0))
    in
      Harness.run ()
    end
end

-- One view per check. {s} is the schema (raw or clean), {tol} the collar tolerance in metres.
-- name: collar_dem_tolerance | WARN
SELECT hole_id, printf('RL %.1f, DEM %.1f', rl, dem_rl) AS detail FROM {s}.collar WHERE abs(rl - dem_rl) > {tol};
-- name: missing_elevation | ERROR
SELECT hole_id, 'no RL' AS detail FROM {s}.collar WHERE rl IS NULL;
-- name: duplicate_hole_id | ERROR
SELECT hole_id, printf('%d collars', count(*)) AS detail FROM {s}.collar GROUP BY hole_id HAVING count(*) > 1;
-- name: shared_location | WARN
SELECT hole_id, printf('%d holes at %.0f, %.0f', n, easting, northing) AS detail
FROM (SELECT *, count(*) OVER (PARTITION BY easting, northing) AS n FROM {s}.collar) WHERE n > 1;
-- name: from_not_less_than_to | ERROR
SELECT hole_id, printf('%.2f to %.2f', depth_from, depth_to) AS detail FROM {s}.interval WHERE depth_from >= depth_to;
-- name: overlapping_intervals | ERROR
SELECT hole_id, printf('starts %.2f, already logged to %.2f', depth_from, deepest) AS detail
FROM (SELECT *, max(depth_to) OVER (PARTITION BY hole_id ORDER BY depth_from, depth_to ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING) AS deepest FROM {s}.interval)
WHERE depth_from < deepest - 0.001;
-- name: gap_in_log | WARN
SELECT hole_id, printf('nothing logged %.2f to %.2f', deepest, depth_from) AS detail
FROM (SELECT *, max(depth_to) OVER (PARTITION BY hole_id ORDER BY depth_from, depth_to ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING) AS deepest FROM {s}.interval)
WHERE depth_from > deepest + 0.01;
-- name: max_depth_exceeds_td | ERROR
SELECT i.hole_id, printf('log %.2f, TD %.2f', max(i.depth_to), any_value(c.total_depth)) AS detail
FROM {s}.interval i JOIN {s}.collar c USING (hole_id) GROUP BY i.hole_id HAVING max(i.depth_to) > any_value(c.total_depth) + 0.05;
-- name: orphan_interval | ERROR
SELECT hole_id, printf('%d intervals, no collar', count(*)) AS detail FROM {s}.interval ANTI JOIN {s}.collar USING (hole_id) GROUP BY hole_id;
-- name: collar_without_log | ERROR
SELECT hole_id, 'no intervals' AS detail FROM {s}.collar ANTI JOIN {s}.interval USING (hole_id);

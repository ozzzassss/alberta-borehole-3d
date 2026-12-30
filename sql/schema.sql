-- Raw tables are loaded untouched so the checks can show what was wrong in the source.
CREATE SCHEMA raw;
CREATE SCHEMA clean;
CREATE TABLE raw.collar   (hole_id VARCHAR, source_id INTEGER, easting DOUBLE, northing DOUBLE, rl DOUBLE, dem_rl DOUBLE, total_depth DOUBLE);
CREATE TABLE raw.interval (hole_id VARCHAR, depth_from DOUBLE, depth_to DOUBLE, material VARCHAR);
-- Clean tables: the database itself refuses orphans, duplicates and reversed intervals.
CREATE TABLE clean.collar (
    hole_id VARCHAR PRIMARY KEY, source_id INTEGER NOT NULL, easting DOUBLE NOT NULL, northing DOUBLE NOT NULL,
    rl DOUBLE NOT NULL, dem_rl DOUBLE NOT NULL, total_depth DOUBLE NOT NULL CHECK (total_depth > 0));
CREATE TABLE clean.interval (
    hole_id VARCHAR NOT NULL REFERENCES clean.collar (hole_id), depth_from DOUBLE NOT NULL CHECK (depth_from >= 0),
    depth_to DOUBLE NOT NULL, geology_code VARCHAR NOT NULL, material VARCHAR, description VARCHAR,
    PRIMARY KEY (hole_id, depth_from), CHECK (depth_to > depth_from));

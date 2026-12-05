

\# NASA CTX Footprint Integrity Audit



\## Research objective



Evaluate archived geographic footprints for three

Mars Reconnaissance Orbiter Context Camera (CTX)

observations returned by NASA PDS Orbital Data Explorer

(ODE).



This work validates metadata integrity and geographic

screening geometry. It does not validate spacecraft

image registration or authorize scientific processing.



\## Geographic search window



\- Longitude: 75–79 degrees east

\- Latitude: 20–23 degrees north

\- Coordinate convention: planetocentric latitude,

&#x20; positive-east longitude

\- Geographic CRS supplied by shapefile archives:

&#x20; Mars\_2000\_Sphere

\- Reference sphere radius: 3,396,190 metres



The CRS is recorded from the archived .prj files.

No coordinate transformations were performed.



\## Observations



\### P02\_001754\_2021\_XI\_22N281W



\- Archive volume: MROX\_0022

\- Bounding coordinates: (77.9300, 21.5380,

&#x20; 78.5300, 22.3114)

\- KML centre: (78.2244, 21.9248)

\- Entire polygon inside search window: yes

\- SHA-256 (ZIP):

&#x20; 93691f38877d4834933fa62ac5b3109682e3f19986242de2f6e2efc15b3314b8

\- SHA-256 (KML):

&#x20; 9e6aa737f979a9ffa6c970e7852f16527147334ad0f55d52593c04f6390f45f7



\### P03\_002176\_2024\_XI\_22N283W



\- Archive volume: MROX\_0039

\- Bounding coordinates: (76.6700, 21.1414,

&#x20; 77.4600, 23.2437)

\- KML centre: (77.0691, 22.1926)

\- Entire polygon inside search window: no

\- Polygon intersects search window: yes

\- SHA-256 (ZIP):

&#x20; 09b0b1ca4cc609996a03505c9363e7c8c3ba62aeb4e6555a1a97904584801486

\- SHA-256 (KML):

&#x20; 6972d351719c2b68ae79fefe1dd70646dc1e48d01db33695b304caa45525629b



\### T01\_000883\_2006\_XI\_20N281W



\- Archive volume: MROX\_0005

\- Bounding coordinates: (78.2000, 20.0016,

&#x20; 78.8000, 20.7747)

\- KML centre: (78.4995, 20.3883)

\- Entire polygon inside search window: yes

\- SHA-256 (ZIP):

&#x20; c931af4e3f7a055b175c519bf31fe61fde5108a6e4390f85f4fe63b71c043fda

\- SHA-256 (KML):

&#x20; cb99782cc1ee2272b301792b5664eb19801d4bc4b7d0a85fb9b52a13c6c7a862



\## Methodology



Source discovery records were preserved from the

earlier NASA ODE query.



Individual KML records contained observation centre

points, not usable image-area polygons.



The separately linked shapefile ZIP archives supplied

three polygon representations per observation:



\- c0a

\- c180a

\- ga



For these three observations, the variants contained

identical geographic polygon geometries.



Each archive was checked for expected filenames,

integrity, bounded size, supplied Mars CRS, polygon

record structure, ring closure, coordinate validity,

geometry topology and agreement between variants.



Each KML centre was checked for containment within

its corresponding polygon.



Pairwise comparisons used Shapely on geographic

longitude/latitude coordinates. These are planar

screening operations, not geodesic surface-area

calculations.



\## Results



\- Three CTX observations evaluated.

\- Nine polygon representations examined.

\- Three valid observation polygons established.

\- Three KML centres covered by their corresponding

&#x20; polygons.

\- All observation polygons intersect the search window.

\- Two footprints are entirely within the search window.

\- One footprint extends beyond its northern boundary.

\- No pair of the three footprints intersects.

\- No common three-observation coverage region exists.



All statements concern the archived ODE geometry.



\## Reproducibility



Run from the project root:



python -m src.pipeline.ctx\_footprint\_audit



This command reads previously archived local metadata,

checks pinned SHA-256 values and writes:



artifacts/ctx\_ode/ctx\_footprint\_audit.json



The command does not contact NASA and does not download

or process planetary raster imagery.



Synthetic offline regression tests are maintained in:



tests/test\_ctx\_footprint\_audit.py



The synthetic fixtures are not substitutes for the

archived NASA observations.



\## Explicit limitations



1\. Footprint derivation methods have not been

&#x20;  independently verified from CTX product labels,

&#x20;  SPICE geometry or archived index provenance.



2\. ODE footprint representations may not have the

&#x20;  registration precision required for image science.



3\. No CTX EDR image raster has been acquired,

&#x20;  calibrated or map-projected.



4\. No MOLA–CTX coordinate registration, vertical

&#x20;  reference reconciliation or resolution compatibility

&#x20;  has been established.



5\. Polygon areas calculated in longitude/latitude

&#x20;  coordinates are square-degree screening quantities,

&#x20;  not Martian surface areas in square kilometres.



6\. Ancillary shapefile DBF and SHX structures have not

&#x20;  been independently validated by the custom parser.



7\. The current audit is scoped to three identified

&#x20;  products and their pinned archive snapshots.



\## Scientific decision



The three observations remain geographically distinct

CTX research candidates.



There is no demonstrated shared CTX observation region.



The appropriate next milestone is a CTX product-label

and footprint-provenance audit, followed by justified

region selection and any necessary calibration and

coordinate-system assessment.



image\_georegistration\_verified: false

ctx\_mola\_alignment\_verified: false

footprint\_derivation\_method\_verified: false

scientific\_processing\_approved: false

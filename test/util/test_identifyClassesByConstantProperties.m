function test_suite = test_identifyClassesByConstantProperties
% Regression for Octave access failures after constructor handle creation.

test_functions = localfunctions();
initTestSuite;

function test_discoveryPreservesMethodAccess
% An existing object and both construction routes must remain usable.
instance = matRad_TestClassDiscoverySub();
assertEqual(instance.run(), 1);
metaClasses = {meta.class.fromName('matRad_TestClassDiscoverySub')};
classes = matRad_identifyClassesByConstantProperties(metaClasses, 'shortName');
assertEqual(instance.runPrivate(), 1);
assertEqual(instance.runProtected(), 1);
assertEqual(instance.run(), 1);
directInstance = matRad_TestClassDiscoverySub();
assertEqual(directInstance.run(), 1);
constructor = classes.handle;
handleInstance = constructor();
assertEqual(handleInstance.run(), 1);
handleInstance = constructor(7);
assertEqual(handleInstance.run(), 7);

function test_discoveryMetadata
metaClasses = {meta.class.fromName('matRad_TestClassDiscoverySub')};
classes = matRad_identifyClassesByConstantProperties(metaClasses, 'shortName', ...
                                                     'defaults', {'Sub'}, 'additionalPropertyNames', {'marker'});
assertEqual(classes.shortName, 'Sub');
assertEqual(classes.marker, 'Base');
assertEqual(classes.className, 'matRad_TestClassDiscoverySub');
assertTrue(isa(classes.handle, 'function_handle'));
assertEqual(size(classes), [1, 1]);

function test_defaultOrderingPreservesConstructorMapping
metaClasses = {meta.class.fromName('matRad_StfGeneratorPhotonIMRT'), ...
               meta.class.fromName('matRad_StfGeneratorPhotonVMAT')};
classes = matRad_identifyClassesByConstantProperties(metaClasses, 'shortName', 'defaults', {'PhotonVMAT'});
assertEqual({classes.shortName}, {'PhotonVMAT', 'PhotonIMRT'});
assertEqual(size(classes), [2, 1]);
for classIx = 1:numel(classes)
    constructor = classes(classIx).handle;
    instance = constructor();
    assertEqual(class(instance), classes(classIx).className);
    assertEqual(instance.shortName, classes(classIx).shortName);
end

function test_emptyDiscovery
classes = matRad_identifyClassesByConstantProperties({}, 'shortName');
assertTrue(isempty(classes));
assertEqual(fieldnames(classes), {'shortName'; 'className'; 'handle'});

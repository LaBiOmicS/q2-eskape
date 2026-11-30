from qiime2.plugin import SemanticType
from q2_types.sample_data import SampleData
from q2_types.feature_data import FeatureData

EskapeIndices = SemanticType(
    'EskapeIndices',
    variant_of=SampleData.field['type']
)

EskapeProfile = SemanticType(
    'EskapeProfile',
    variant_of=SampleData.field['type']
)

EskapeMapping = SemanticType(
    'EskapeMapping',
    variant_of=FeatureData.field['type']
)

EskapeSensitivity = SemanticType(
    'EskapeSensitivity',
    variant_of=SampleData.field['type']
)

# User-supplied EUCAST intrinsic resistance weight table
EucastWeights = SemanticType('EucastWeights')

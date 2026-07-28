#!/usr/bin/env bash
# Build and push the per-OG worker image to ECR for AWS Batch execution.
#
# Run from the repo root. Requires Docker (with buildx) and AWS credentials.
# The Batch compute instances are x86_64, so the image MUST be linux/amd64.
set -euo pipefail

REGION="${REGION:-us-west-1}"
ACCOUNT_ID="${ACCOUNT_ID:-$(aws sts get-caller-identity --query Account --output text)}"
REPO="${REPO:-asp-bioutility}"
TAG="${TAG:-latest}"
IMAGE="${ACCOUNT_ID}.dkr.ecr.${REGION}.amazonaws.com/${REPO}"

echo "Building ${IMAGE}:${TAG} (linux/amd64)"

# Create the ECR repo if it doesn't exist.
aws ecr describe-repositories --repository-names "${REPO}" --region "${REGION}" >/dev/null 2>&1 \
  || aws ecr create-repository --repository-name "${REPO}" --region "${REGION}" >/dev/null

# Login.
aws ecr get-login-password --region "${REGION}" \
  | docker login --username AWS --password-stdin "${ACCOUNT_ID}.dkr.ecr.${REGION}.amazonaws.com"

# Build for linux/amd64 and push.
# --provenance=false --sbom=false: without them, buildx attaches an in-toto
# attestation and pushes a manifest INDEX. AWS Batch's ECS agent can't pull that
# ("CannotPullContainerError: unsupported media type application/vnd.in-toto+json"),
# so we push a plain single-platform image manifest instead.
docker buildx build --platform linux/amd64 -f Dockerfile.aws \
  --provenance=false --sbom=false \
  -t "${IMAGE}:${TAG}" --push .

# Print the immutable digest — pin THIS in nextflow.aws.config, not :latest.
DIGEST=$(aws ecr describe-images --repository-name "${REPO}" --region "${REGION}" \
  --image-ids imageTag="${TAG}" --query 'imageDetails[0].imageDigest' --output text)
echo "Pushed. Pin this digest in the aws profile:"
echo "  ${IMAGE}@${DIGEST}"

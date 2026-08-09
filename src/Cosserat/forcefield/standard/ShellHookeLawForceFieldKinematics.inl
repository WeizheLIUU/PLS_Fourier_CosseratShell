	double strainEnergyDensityAt(const SectionStrains &q,
								 const StartPoses &starts,
								 const SectionStrains &qRef,
								 const StartPoses &startsRef,
								 const unsigned int strip,
								 const double x,
								 const double lambda) const
	{
		const ShellState state = shellStrainAt(q, starts, strip, x, lambda);
		const ShellState ref = shellStrainAt(qRef, startsRef, strip, x, lambda);
		const auto metric = Cosserat::shell::shellReferenceMetric(ref.g, ref.xi1, ref.xi2);
		const Vec12d delta = metric.parameterToMaterial * (state.Xi - ref.Xi);
		return 0.5 * delta.dot(materialMatrixForStrip(strip) * delta);
	}

	double drawScalarAt(const SectionStrains &q,
						const StartPoses &starts,
						const SectionStrains &qRef,
						const StartPoses &startsRef,
						const unsigned int strip,
						const double x,
						const double lambda) const
	{
		const ShellState state = shellStrainAt(q, starts, strip, x, lambda);
		const ShellState ref = shellStrainAt(qRef, startsRef, strip, x, lambda);
		const auto metric = Cosserat::shell::shellReferenceMetric(ref.g, ref.xi1, ref.xi2);
		const Vec12d delta = metric.parameterToMaterial * (state.Xi - ref.Xi);
		if (drawColorQuantity == "strainNorm")
			return delta.norm();
		return 0.5 * delta.dot(materialMatrixForStrip(strip) * delta);
	}

	// PCS strain is discontinuous at an axial section boundary.  The mechanics
	// retains that discontinuity.  For visualization only, project its scalar to
	// shared axial nodes by averaging the two one-sided limits, then linearly
	// interpolate the nodal values inside each section.  This is the usual
	// discontinuous-cell to continuous-vertex post-processing operation.
	double drawOverlayScalarAt(const SectionStrains &q,
							   const StartPoses &starts,
							   const SectionStrains &qRef,
							   const StartPoses &startsRef,
							   const unsigned int strip,
							   const double x,
							   const double lambda) const
	{
		const double u = std::clamp(x, 0.0, 1.0);
		const double epsilon = std::min(1.0e-14, 0.25 / static_cast<double>(nSections));
		const auto nodeScalar = [&](const unsigned int node) {
			const double nodeU = static_cast<double>(node) / static_cast<double>(nSections);
			if (node == 0 || node == nSections)
				return drawScalarAt(q, starts, qRef, startsRef, strip, nodeU, lambda);
			const double left = drawScalarAt(q, starts, qRef, startsRef, strip, nodeU - epsilon, lambda);
			const double right = drawScalarAt(q, starts, qRef, startsRef, strip, nodeU + epsilon, lambda);
			return 0.5 * (left + right);
		};

		const double scaled = u * static_cast<double>(nSections);
		const unsigned int section = std::min<unsigned int>(nSections - 1, static_cast<unsigned int>(scaled));
		const double alpha = std::clamp(scaled - static_cast<double>(section), 0.0, 1.0);
		return (1.0 - alpha) * nodeScalar(section) + alpha * nodeScalar(section + 1);
	}

		void drawStrainEnergyOverlay(
				const sofa::core::visual::VisualParams *vparams,
				const VecCoord &x,
				const ShellHookeLawForceField<DataTypes> &owner) const
		{
			if (!drawStrainEnergy || !vparams || !vparams->drawTool())
				return;
			if (!vparams->displayFlags().getShowForceFields())
				return;
			if (x.size() != stateEntryCount() || referenceRest.size() != stateEntryCount())
				return;

			const SectionStrains q = toSectionStrains(x, nRods, nSections);
			const std::vector<Transform> bases = currentRodBases(owner, true);
			const StartPoses starts = Cosserat::shell::rodStartPoses(q, bases, rodXNodes);
			const SectionStrains qRef = toSectionStrains(referenceRest, nRods, nSections);
			const StartPoses startsRef = Cosserat::shell::rodStartPoses(qRef, rodBases, rodXNodes);

		std::vector<sofa::type::Vec3> points;
		std::vector<double> scalars;
		// Preserve the user-selected local minimum while keeping sparse shells
		// visually smooth in both material directions.
		const auto adaptiveSamples = [](const unsigned int configured, const unsigned int patchCount) {
			constexpr unsigned int targetSamples = 48;
			constexpr unsigned int maxSamplesPerPatch = 24;
			const unsigned int required = std::max(
					1u, (targetSamples + std::max(1u, patchCount) - 1) / std::max(1u, patchCount));
			return std::min(maxSamplesPerPatch, std::max(configured, required));
		};
		const unsigned int axialSamples = adaptiveSamples(drawSamplesPerSection, nSections);
		const unsigned int transverseSamples = adaptiveSamples(drawSamplesPerStrip, stripCount());
		const std::size_t quadCount = static_cast<std::size_t>(stripCount())
									* nSections
									* axialSamples
									* transverseSamples;
		points.reserve(4 * quadCount);
		scalars.reserve(4 * quadCount);

		const auto addVertex = [&](const SectionStrains &qNow,
								   const StartPoses &startsNow,
								   const unsigned int strip,
								   const double xSample,
								   const double lambda) {
			const ShellState state = shellStrainAt(qNow, startsNow, strip, xSample, lambda);
			const double e = drawOverlayScalarAt(qNow, startsNow, qRef, startsRef, strip, xSample, lambda);
			points.push_back(toSofaVec3(state.g.r));
			scalars.push_back(e);
		};

		for (unsigned int strip = 0; strip < stripCount(); ++strip) {
			for (unsigned int sec = 0; sec < nSections; ++sec) {
				const double x0 = static_cast<double>(sec) / static_cast<double>(nSections);
				const double x1 = static_cast<double>(sec + 1) / static_cast<double>(nSections);
				for (unsigned int ia = 0; ia < axialSamples; ++ia) {
					const double a0 = static_cast<double>(ia) / axialSamples;
					const double a1 = static_cast<double>(ia + 1) / axialSamples;
					const double xa = (1.0 - a0) * x0 + a0 * x1;
					const double xb = (1.0 - a1) * x0 + a1 * x1;
					for (unsigned int il = 0; il < transverseSamples; ++il) {
						const double l0 = static_cast<double>(il) / transverseSamples;
						const double l1 = static_cast<double>(il + 1) / transverseSamples;
						addVertex(q, starts, strip, xa, l0);
						addVertex(q, starts, strip, xa, l1);
						addVertex(q, starts, strip, xb, l1);
						addVertex(q, starts, strip, xb, l0);
					}
				}
			}
			}

			if (!points.empty()) {
				double minValue = drawEnergyMin;
			double maxValue = drawEnergyMax;
			if (drawAutoRange) {
				minValue = 0.0;
				maxValue = 0.0;
				for (const double value : scalars)
					if (std::isfinite(value))
						maxValue = std::max(maxValue, value);
				maxValue *= 1.05;
			}
			if (!(maxValue > minValue)) {
				minValue = 0.0;
				maxValue = 1.0;
			}
			std::vector<sofa::type::RGBAColor> colors;
			colors.reserve(scalars.size());
			const bool isNumericallyUndeformed =
				drawAutoRange && drawColorQuantity == "strainNorm" && maxValue <= 1.0e-8;
			for (const double value : scalars)
			{
				// Keep the shell visible at zero strain.  A fixed neutral color avoids
				// mapping floating-point noise over the full automatic color range.
				colors.push_back(isNumericallyUndeformed
					? sofa::type::RGBAColor(0.12f, 0.42f, 0.88f, static_cast<float>(drawOverlayAlpha))
					: energyColor(value, minValue, maxValue, drawOverlayAlpha));
			}

			auto *drawTool = vparams->drawTool();
			const auto stateLifeCycle = drawTool->makeStateLifeCycle();
			drawTool->setLightingEnabled(false);
			drawTool->drawQuads(points, colors);
			drawTool->setLightingEnabled(true);
		}
	}

	ExactKinematicsCache buildExactKinematicsCache(
		const SectionStrains &q,
		const std::vector<Transform> &bases) const
	{
		constexpr double a = 0.57735026918962576451;
		const std::array<double, 2> abscissae{-a, a};
		ExactKinematicsCache cache{
			ExactStepCache(nRods, std::vector<ExactSectionStep>(nSections)),
			ExactPointCache(nRods, std::vector<ExactPointStep>(2 * nSections)),
		};
		for (unsigned int rod = 0; rod < nRods; ++rod) {
			Transform start = bases[rod];
			for (unsigned int sec = 0; sec < nSections; ++sec) {
				const double Lk = sectionLength(rod, sec);
				for (std::size_t shIndex = 0; shIndex < abscissae.size(); ++shIndex) {
					const double s = 0.5 * Lk * (1.0 + abscissae[shIndex]);
					const std::size_t point = static_cast<std::size_t>(2 * sec) + shIndex;
					const Transform local = se3Exp(q[rod][sec], s);
					auto &pointStep = cache.points[rod][point];
					pointStep.P = adjointSE3(inverseTransform(local));
					pointStep.Jloc = s * rightJacobianSE3(s * q[rod][sec]);
					pointStep.state.rod = rod;
					pointStep.state.section = sec;
					pointStep.state.s = s;
					pointStep.state.xi = q[rod][sec];
					pointStep.state.g = multiply(start, local);
				}
				const Transform fullStep = se3Exp(q[rod][sec], Lk);
				cache.sections[rod][sec].P = adjointSE3(inverseTransform(fullStep));
				cache.sections[rod][sec].Jloc = Lk * rightJacobianSE3(Lk * q[rod][sec]);
				start = multiply(start, fullStep);
			}
		}
		return cache;
	}

	std::vector<MatX6d> zetaTraceExactCompactRod(const unsigned int rod,
												 const ExactStepCache &exactSteps) const
	{
		const Eigen::Index r = rodDofCount();
		MatX6d zetaStart = MatX6d::Zero(r, 6);
		std::vector<MatX6d> starts;
		starts.reserve(nSections);

		for (unsigned int sec = 0; sec < nSections; ++sec) {
			const Eigen::Index prefixRows = static_cast<Eigen::Index>(6 * (sec + 1));
			starts.push_back(zetaStart.topRows(prefixRows));
			const Mat6d &P = exactSteps[rod][sec].P;
			const Mat6d &Jloc = exactSteps[rod][sec].Jloc;
			MatX6d zetaEnd = zetaStart * P.transpose();
			addSectionDxiNT(zetaEnd, sec, Jloc, r);
			zetaStart = zetaEnd;
		}
		return starts;
	}

	RodCompactTraceCache buildRodCompactTraceCache(const ExactKinematicsCache &exact) const
	{
		RodCompactTraceCache cache(nRods);
		for (unsigned int rod = 0; rod < nRods; ++rod) {
			auto &trace = cache[rod];
			trace.exactStarts = zetaTraceExactCompactRod(rod, exact.sections);
			trace.exactPoints.resize(2 * nSections);
			for (unsigned int axialPoint = 0; axialPoint < 2 * nSections; ++axialPoint) {
				const unsigned int section = axialPoint / 2;
				const Eigen::Index prefixRows = static_cast<Eigen::Index>(6 * (section + 1));
				const ExactPointStep &step = exact.points[rod][axialPoint];
				MatX6d zeta = trace.exactStarts[section] * step.P.transpose();
				addSectionDxiNT(zeta, section, step.Jloc, prefixRows);
				trace.exactPoints[axialPoint] = std::move(zeta);
			}
		}
		return cache;
	}

	StripAssemblyContext buildStripContext(const unsigned int strip,
												   const RodCompactTraceCache &compactTraceCache) const
	{
		const StripTopologyContext &topo = stripTopologyCache[strip];
		StripAssemblyContext context;
		context.strip = strip;
		context.leftRod = topo.leftRod;
		context.rightRod = topo.rightRod;
		context.leftCompact = &compactTraceCache[topo.leftRod];
		context.rightCompact = &compactTraceCache[topo.rightRod];
		return context;
	}

	Mat12x jacobianXiAnalyticCompact(const GaussPoint &gp,
									 const ShellState &state,
									 const StripAssemblyContext &context,
									 const Eigen::Index prefixRows) const
	{
		const MatX6d &z0 = context.leftCompact->exactPoints[gp.axialPoint];
		const MatX6d &z1 = context.rightCompact->exactPoints[gp.axialPoint];

		const Eigen::Index sectionBase = static_cast<Eigen::Index>(state.section * 6);
		Mat12x B = Mat12x::Zero(12, 2 * prefixRows);

		const Mat6d identity = Mat6d::Identity();
		const auto buildRodBlock = [&](const Mat6x &dRelative,
										 const Mat6x &dXi0,
										 const Mat6x &dXi1) {
			const Mat6x dLog = state.logJacobianInverse * dRelative;
			const Mat6x dRelativeAdjointXi0 = state.relativeAdjointDerivative * dLog;
			const Mat6x dJacobianTimesLogX = state.logJacobianDerivative * dLog;
			const Mat6x dLogX = -state.logJacobianInverse * dJacobianTimesLogX
				+ state.logJacobianInverse
					* (dXi1 - dRelativeAdjointXi0 - state.relativeInverseAdjoint * dXi0);
			Mat12x block(12, prefixRows);
			block.topRows(6) = state.geodesicAdjointDerivative * dLog
				+ state.geodesicInverseAdjoint * dXi0
				+ state.geodesicJacobianDerivative * (state.lambda * dLog)
				+ state.geodesicJacobian * (state.lambda * dLogX);
			block.bottomRows(6) = dLog;
			const Mat12x transformed = gp.parameterToMaterial * block;
			return transformed;
		};

		const Mat6x zero = Mat6x::Zero(6, prefixRows);
		Mat6x leftCurrentSection = Mat6x::Zero(6, prefixRows);
		Mat6x rightCurrentSection = Mat6x::Zero(6, prefixRows);
		leftCurrentSection.block(0, sectionBase, 6, 6)
			= rodLength(state.leftRod) * identity;
		rightCurrentSection.block(0, sectionBase, 6, 6)
			= rodLength(state.rightRod) * identity;
		B.leftCols(prefixRows) = buildRodBlock(
			-state.relativeInverseAdjoint * z0.transpose(), leftCurrentSection, zero);
		B.rightCols(prefixRows) = buildRodBlock(z1.transpose(), zero, rightCurrentSection);
		return B;
	}

	Cache buildCacheSecond(const GaussPoint &gp,
						   const ShellState &state,
						   const StripAssemblyContext &context,
						   const Vec12d &S) const
	{
		Cache cache;
		cache.S = S;
		const Eigen::Index prefixRows = static_cast<Eigen::Index>(6 * (gp.section + 1));
		cache.compactRows = prefixRows;
		cache.Bpcs = jacobianXiAnalyticCompact(gp, state, context, prefixRows);
		return cache;
	}
